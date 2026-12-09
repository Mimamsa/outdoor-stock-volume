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

namespace {
/** @brief 對固定代表點執行既有 RANSAC、精修與有效性檢查。 / Fit and validate a fixed representative bank.
 * @param[in] candidates 每個 1 m 格的一個實際量測（m）。 / One measured representative per 1 m cell (m).
 * @param[in] preferSupport 在下方點仍不超過 20% 時，以支撐數優先。 / Prefer support subject to the unchanged 20% below-plane limit.
 * @return 平面、同一代表點集合的支撐率與失敗診斷。 / Plane, support on this bank and failure diagnostics.
 */
GroundPlane fitGroundCandidates(const std::vector<Eigen::Vector3d>& candidates,bool preferSupport=false) {
    GroundPlane result;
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
        if(preferSupport&&below>.2*candidates.size())continue;
        double score=preferSupport?double(inliers)-1e-6*below:double(inliers)-2.0*below;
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
}

/**
 * @cond IMPLEMENTATION_NOTES
 * @brief 先估計低位地面，僅在弱支撐受低位雜層干擾時檢查主要量測層。 / Estimate low ground, checking dominant layers only for weak low fits.
 * @param[in] points 完整來源量測（m），不修改座標或強度。 / Complete observations (m); coordinates and intensity stay unchanged.
 * @return 有量測支撐的平面；候選不足或證據不合格時附錯誤。 / Supported plane, or diagnostics on insufficient evidence.
 * @endcond
 */
GroundPlane estimateGround(const std::vector<Point>& points) {
    using Key=std::pair<long long,long long>;
    std::map<Key,std::vector<float>> cells;
    for(const auto& p:points) {
        if(!std::isfinite(p.x)||!std::isfinite(p.y)||!std::isfinite(p.z)||std::abs(double(p.x))>1e15||std::abs(double(p.y))>1e15)continue;
        cells[{static_cast<long long>(std::floor(p.x)),static_cast<long long>(std::floor(p.y))}].push_back(p.z);
    }
    std::vector<Eigen::Vector3d> low,modal;std::map<Key,size_t> lookup;
    size_t replaced=0;
    for(auto& entry:cells) {
        auto& zs=entry.second;if(zs.size()<5)continue;
        size_t k=zs.size()/10;std::nth_element(zs.begin(),zs.begin()+k,zs.end());double lower=zs[k],mode=lower;
        auto sorted=zs;std::sort(sorted.begin(),sorted.end());size_t left=0,bestLeft=0,bestCount=0;
        for(size_t right=0;right<sorted.size();++right){while(sorted[right]-sorted[left]>.3)++left;
            if(right-left+1>bestCount){bestCount=right-left+1;bestLeft=left;}}
        if(bestCount*2>=sorted.size())mode=sorted[bestLeft+(bestCount-1)/2];
        replaced+=mode-lower>.3;
        lookup[entry.first]=low.size();
        low.emplace_back(entry.first.first+.5,entry.first.second+.5,lower);
        modal.emplace_back(entry.first.first+.5,entry.first.second+.5,mode);
    }
    // 代表高度始終還原成實際量測 XY，保持舊低位候選及中心化精修的行為。
    // Recover actual XY for both banks; preserve original low representatives exactly.
    std::vector<double> lowDistance(low.size(),1e300),modeDistance(low.size(),1e300),lowTarget,modeTarget;
    for(size_t i=0;i<low.size();++i){lowTarget.push_back(low[i].z());modeTarget.push_back(modal[i].z());}
    for(const auto& p:points) {
        if(!std::isfinite(p.x)||!std::isfinite(p.y)||!std::isfinite(p.z)||std::abs(double(p.x))>1e15||std::abs(double(p.y))>1e15)continue;
        auto it=lookup.find({static_cast<long long>(std::floor(p.x)),static_cast<long long>(std::floor(p.y))});if(it==lookup.end())continue;
        size_t i=it->second;double dl=std::abs(p.z-lowTarget[i]),dm=std::abs(p.z-modeTarget[i]);
        if(dl<lowDistance[i]){lowDistance[i]=dl;low[i]={p.x,p.y,p.z};}
        if(dm<modeDistance[i]){modeDistance[i]=dm;modal[i]={p.x,p.y,p.z};}
    }
    if(low.size()>20000){std::vector<Eigen::Vector3d> a,b;a.reserve(20000);b.reserve(20000);
        for(size_t i=0;i<20000;++i){size_t k=i*low.size()/20000;a.push_back(low[k]);b.push_back(modal[k]);}low.swap(a);modal.swap(b);}
    auto original=fitGroundCandidates(low);auto refined=original;
    // 僅弱低位擬合重比同一候選集合；原扣分可能偏好少數下層，而非主要地面。
    // Recheck weak fits on the same bank: a below-point penalty can favor a minority lower layer.
    if(original.valid&&original.supportRatio<.2) {
        auto supported=fitGroundCandidates(low,true);
        if(supported.valid&&supported.supportRatio>=original.supportRatio+.05&&supported.supportRatio>=1.35*original.supportRatio) {
            std::vector<double> shifts;size_t above=0,lower=0;
            double scale=std::sqrt(1+supported.a*supported.a+supported.b*supported.b);
            for(const auto& p:low)if(std::abs(p.z()-supported.a*p.x()-supported.b*p.y()-supported.c)<=.15*scale){
                double shift=(supported.a-original.a)*p.x()+(supported.b-original.b)*p.y()+supported.c-original.c;
                shifts.push_back(shift);above+=shift>0;lower+=shift<-.1;
            }
            size_t middle=shifts.size()/2;std::nth_element(shifts.begin(),shifts.begin()+middle,shifts.end());
            if(above>=.6*shifts.size()&&lower<=.1*shifts.size()&&shifts[middle]>=.05&&shifts[middle]<=1.){supported.supportRefined=true;refined=supported;}
        }
    }
    if(!original.valid||original.supportRatio>=.2||replaced<double(lookup.size())*.2)return refined;
    auto alternative=fitGroundCandidates(modal);
    if(!alternative.valid||alternative.supportRatio<.5||alternative.supportRatio<original.supportRatio+.25)return refined;
    std::vector<double> offsets;size_t above=0,lower=0;
    const double scale=std::sqrt(1+alternative.a*alternative.a+alternative.b*alternative.b);
    for(const auto& p:modal)if(std::abs(p.z()-alternative.a*p.x()-alternative.b*p.y()-alternative.c)<=.15*scale){
        double offset=(alternative.a-original.a)*p.x()+(alternative.b-original.b)*p.y()+alternative.c-original.c;
        offsets.push_back(offset);above+=offset>.3;lower+=offset<-.3;
    }
    if(offsets.empty()||above<.75*offsets.size()||lower>.05*offsets.size())return refined;
    size_t middle=(offsets.size()-1)/2;std::nth_element(offsets.begin(),offsets.begin()+middle,offsets.end());
    if(offsets[middle]<.5)return refined;
    alternative.dominantLayer=true;return alternative;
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
