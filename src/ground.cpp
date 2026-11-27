/**
 * @file ground.cpp
 * @brief 穩健地平面估計與剛體座標歸零。 / Robust ground-plane estimation and rigid normalization.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#include "cloud.h"
#include <Eigen/Dense>
#include <Eigen/Geometry>
#include <algorithm>
#include <cmath>
#include <map>
#include <random>
#include <stdexcept>

/**
 * @cond IMPLEMENTATION_NOTES
 * @brief 以空間均衡的低位代表點穩健估計地面平面。 / Robustly estimate ground from spatially balanced low representatives.
 * @param[in] points 完整來源點雲（m），保留供幾何限制，不受預覽抽樣影響。 / Full source cloud (m), retained for geometric constraints and independent of preview sampling.
 * @return 地面係數與支撐誤差；無足夠支撐時 valid=false 並附 error。 / Plane and support statistics; invalid with error when unsupported.
 * @endcond
 */
GroundPlane estimateGround(const std::vector<Point>& points) {
    GroundPlane result;
    // 空間均衡的低位候選，避免密集料面主導投票，也避免單一最低雜點決定地面。
    // Low representatives balance spatial support; neither dense pile surfaces nor one minimum sets ground.
    std::map<std::pair<long long,long long>,std::vector<float>> cells;
    for(const auto& p:points) {
        if(!std::isfinite(p.x)||!std::isfinite(p.y)||!std::isfinite(p.z)||std::abs(double(p.x))>1e15||std::abs(double(p.y))>1e15)continue;
        cells[{static_cast<long long>(std::floor(p.x)),static_cast<long long>(std::floor(p.y))}].push_back(p.z);
    }
    std::vector<Eigen::Vector3d> candidates;
    for(auto& entry:cells) {
        auto& z=entry.second;if(z.size()<5)continue;
        size_t k=z.size()/10;std::nth_element(z.begin(),z.begin()+k,z.end());
        // 儲存實際 XY，非格中心，避免傾斜地面產生半格誤差。
        // Actual XY is recovered below, avoiding half-cell error on tilted ground.
        candidates.emplace_back(entry.first.first+.5,entry.first.second+.5,z[k]);
    }
    // 代表點需用實際座標；尋找最接近低位分位數的量測。
    std::map<std::pair<long long,long long>,size_t> lookup;
    for(size_t i=0;i<candidates.size();++i)lookup[{static_cast<long long>(std::floor(candidates[i].x())),static_cast<long long>(std::floor(candidates[i].y()))}]=i;
    std::vector<double> bestDistance(candidates.size(),1e300);
    for(const auto& p:points) {
        if(!std::isfinite(p.x)||!std::isfinite(p.y)||!std::isfinite(p.z)||std::abs(double(p.x))>1e15||std::abs(double(p.y))>1e15)continue;
        auto it=lookup.find({static_cast<long long>(std::floor(p.x)),static_cast<long long>(std::floor(p.y))});if(it==lookup.end())continue;
        size_t i=it->second;double target=cells[it->first][cells[it->first].size()/10];double d=std::abs(p.z-target);
        if(d<bestDistance[i]){bestDistance[i]=d;candidates[i]={p.x,p.y,p.z};}
    }
    if(candidates.size()>20000) {
        std::vector<Eigen::Vector3d> sample;sample.reserve(20000);
        for(size_t i=0;i<20000;++i)sample.push_back(candidates[i*candidates.size()/20000]);
        candidates.swap(sample);
    }
    result.candidates=candidates.size();
    if(candidates.size()<30){result.error="地面候選不足（至少 30 個有效 1 m 格）";return result;}
    constexpr double tolerance=.15,maxSlope=.364; // 20 degrees; approximate Z-up prerequisite.
    std::mt19937 rng(20261102);std::uniform_int_distribution<size_t> pick(0,candidates.size()-1);
    Eigen::Vector3d best(0,0,0);double bestScore=-1e300;
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 計數地面候選平面的近鄰支撐與下方離群點。 / Count ground-plane support and below-plane outliers.
     * @param[in] abc 地面係數 a、b、c，Z=aX+bY+c。 / Ground coefficients a, b, c, with Z=aX+bY+c.
     * @param[in,out] inliers 輸出容許距離內的支撐數。 / Receives support count within tolerance.
     * @param[in,out] below 輸出低於地面的離群數。 / Receives below-plane outlier count.
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @par 輸出與副作用 / Output and effects
     * 無回傳值；依上述功能更新捕獲的容器、狀態或繪圖輸出。 / No return value; updates captured containers, state or rendering as described above.
     * @endcond
     */
    auto evaluate=[&](const Eigen::Vector3d& abc,size_t& inliers,size_t& below) {
        inliers=below=0;double scale=std::sqrt(1+abc.x()*abc.x()+abc.y()*abc.y());
        for(const auto& p:candidates){double d=(p.z()-abc.x()*p.x()-abc.y()*p.y()-abc.z())/scale;if(std::abs(d)<=tolerance)++inliers;else if(d< -tolerance)++below;}
    };
    for(int trial=0;trial<1200;++trial) {
        auto p=candidates[pick(rng)],q=candidates[pick(rng)],r=candidates[pick(rng)];auto n=(q-p).cross(r-p).eval();
        if(std::abs(n.z())<1e-8)continue;
        Eigen::Vector3d abc(-n.x()/n.z(),-n.y()/n.z(),n.dot(p)/n.z());
        if(std::hypot(abc.x(),abc.y())>maxSlope)continue;
        size_t inliers,below;evaluate(abc,inliers,below);
        double score=double(inliers)-2.0*below;
        if(score>bestScore){bestScore=score;best=abc;}
    }
    // 中心化最小平方法精修 RANSAC 內點，避免全域座標造成病態矩陣。
    // Centered least-squares refinement avoids ill conditioning from global offsets.
    for(int iteration=0;iteration<3;++iteration) {
        Eigen::Vector3d mean=Eigen::Vector3d::Zero();size_t count=0;double scale=std::sqrt(1+best.x()*best.x()+best.y()*best.y());
        for(const auto& p:candidates)if(std::abs(p.z()-best.x()*p.x()-best.y()*p.y()-best.z())<=tolerance*scale){mean+=p;++count;}
        if(count<3)break;
        mean/=double(count);
        Eigen::Matrix2d cov=Eigen::Matrix2d::Zero();Eigen::Vector2d rhs=Eigen::Vector2d::Zero();
        for(const auto& p:candidates)if(std::abs(p.z()-best.x()*p.x()-best.y()*p.y()-best.z())<=tolerance*scale){auto d=(p-mean).eval();cov+=d.head<2>()*d.head<2>().transpose();rhs+=d.head<2>()*d.z();}
        Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> eig(cov/double(count));
        if(eig.eigenvalues().minCoeff()<1){result.error="地面候選覆蓋過窄，無法可靠估平面";return result;}
        Eigen::Vector2d slopes=cov.ldlt().solve(rhs);best={slopes.x(),slopes.y(),mean.z()-slopes.dot(mean.head<2>())};
    }
    size_t below;evaluate(best,result.inliers,below);result.supportRatio=double(result.inliers)/candidates.size();result.belowRatio=double(below)/candidates.size();
    if(result.inliers<30||result.supportRatio<.10||result.belowRatio>.2||std::hypot(best.x(),best.y())>maxSlope||!best.allFinite()) {
        result.error=QString("低位地平面未通過檢查：支撐 %1/%2（%3%，需至少 10% 且 30 點）；平面下方 %4%（最多 20%）；坡度 %5°（最多 20°）；保留原座標")
            .arg(qulonglong(result.inliers)).arg(qulonglong(result.candidates)).arg(result.supportRatio*100,0,'f',2)
            .arg(result.belowRatio*100,0,'f',2).arg(std::atan(std::hypot(best.x(),best.y()))*180/std::acos(-1.),0,'f',2);return result;
    }
    double squared=0,scale=std::sqrt(1+best.x()*best.x()+best.y()*best.y());
    for(const auto& p:candidates){double d=(p.z()-best.x()*p.x()-best.y()*p.y()-best.z())/scale;if(std::abs(d)<=tolerance)squared+=d*d;}
    result.a=best.x();result.b=best.y();result.c=best.z();result.rmse=std::sqrt(squared/result.inliers);result.valid=true;return result;
}
/**
 * @cond IMPLEMENTATION_NOTES
 * @brief 將地面剛體對齊至 Z=0，保留距離與強度。 / Rigidly align ground to Z=0 while preserving distances and intensity.
 * @param[in,out] points 原座標點雲，原地更新 XYZ（m）。 / Source points; XYZ updated in place (m).
 * @param[in] ground 有效的原座標地面估計；無效時不處理。 / Source-frame ground estimate; invalid input is ignored.
 * @par 輸出與副作用 / Output and effects
 * 無回傳值；輸出為上述原地資料更新或物件／繪圖狀態變更。 / No return value; output is the in-place data or object/rendering state update described above.
 * @endcond
 */
void normalizeGround(std::vector<Point>& points,const GroundPlane& ground) {
    if(!ground.valid)throw std::runtime_error("Cannot normalize an invalid ground plane");
    Eigen::Vector3d normal(-ground.a,-ground.b,1);normal.normalize();
    const Eigen::Matrix3d rotation=Eigen::Quaterniond::FromTwoVectors(normal,Eigen::Vector3d::UnitZ()).toRotationMatrix();
    for(auto& p:points){Eigen::Vector3d v=rotation*Eigen::Vector3d(p.x,p.y,double(p.z)-ground.c);p.x=float(v.x());p.y=float(v.y());p.z=float(v.z());}
}
