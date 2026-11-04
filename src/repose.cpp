/**
 * @file repose.cpp
 * @brief 實測自由側坡角度估計及平頂保護下的柔性側坡上限。 / Measured free-flank angles and soft slope limits with flat-top protection.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#include "repose.h"
#include "roi.h"
#include "walls.h"
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <Eigen/IterativeLinearSolvers>
#include <algorithm>
#include <cmath>
#include <map>

namespace {
constexpr double pi=3.14159265358979323846;
/**
 * @brief 以 nth_element 取得次序統計量，不修改呼叫端資料。 / Obtain an order statistic using nth_element without modifying caller data.
 * @param[in] v 數值副本，允許在函數內重排。 / Value copy, reordered internally.
 * @param[in] q 分位比例（0～1）；呼叫端須保證範圍有效。 / Quantile fraction (0–1); caller must provide a valid range.
 * @return 指定次序的值；空集合回傳 0。 / Requested order statistic; zero for empty input.
 */
double percentile(std::vector<double> v,double q) {
    if(v.empty())return 0;
    size_t i=size_t(q*(v.size()-1));std::nth_element(v.begin(),v.begin()+i,v.end());return v[i];
}
}
/**
 * @cond IMPLEMENTATION_NOTES
 * @brief 從空間均衡且近似平面的自由側坡估計角度。 / Estimate inclination from spatially balanced, locally planar free flanks.
 * @param[in] points 完整來源點雲（m），保留供幾何限制，不受預覽抽樣影響。 / Full source cloud (m), retained for geometric constraints and independent of preview sampling.
 * @param[in] roi 地面歸零座標中的有效料堆 ROI。 / Valid pile ROI in the ground-normalized frame.
 * @param[in] walls 有限牆面報告；指標為 nullptr 時不使用牆限制。 / Finite-wall report; a null pointer disables wall constraints.
 * @return 角度及四分位數（度）、樣本數；支撐不足時無效並附 error。 / Angle and quartiles (degrees), sample count; invalid with error when unsupported.
 * @endcond
 */
ReposeEstimate estimateReposeAngle(const std::vector<Point>& points,const RoiResult& roi,const WallReport* walls) {
    ReposeEstimate out;
    if(!roi.valid){out.error="安息角估計需要有效 ROI";return out;}
    constexpr double step=.5,radius=1.5;
    /** @brief 單格的量測／累積統計暫存。 / Per-cell measurements or accumulated statistics. */
    struct Cell {std::vector<float> z;double x=0,y=0;};
    using Key=std::pair<long long,long long>;
    std::map<Key,Cell> cells;
    for(const auto& p:points)if(std::isfinite(p.x)&&std::isfinite(p.y)&&std::isfinite(p.z)&&p.z>.2&&roi.contains(p)) {
        auto& c=cells[{static_cast<long long>(std::floor(p.x/step)),static_cast<long long>(std::floor(p.y/step))}];
        c.x+=p.x;c.y+=p.y;c.z.push_back(p.z);
    }
    std::map<Key,Eigen::Vector3d> anchors;
    for(auto& e:cells)if(e.second.z.size()>=2) {
        auto& c=e.second;size_t i=(c.z.size()-1)*4/5;std::nth_element(c.z.begin(),c.z.begin()+i,c.z.end());
        anchors.emplace(e.first,Eigen::Vector3d(c.x/c.z.size(),c.y/c.z.size(),c.z[i]));
    }
    std::vector<double> angles;size_t ordinal=0,stride=std::max<size_t>(1,(anchors.size()+7999)/8000);
    for(const auto& e:anchors) {
        if(ordinal++%stride||e.second.z()<.5)continue;
        if(walls&&walls->blocksXY(e.second.x(),e.second.y(),2*radius))continue;
        std::vector<Eigen::Vector3d> patch;
        for(int dx=-3;dx<=3;++dx)for(int dy=-3;dy<=3;++dy) {
            auto it=anchors.find({e.first.first+dx,e.first.second+dy});if(it==anchors.end())continue;
            if((it->second-e.second).head<2>().squaredNorm()<=radius*radius)patch.push_back(it->second);
        }
        if(patch.size()<12)continue;
        Eigen::Vector3d mean=Eigen::Vector3d::Zero();for(const auto& p:patch)mean+=p;mean/=patch.size();
        Eigen::Matrix2d cov=Eigen::Matrix2d::Zero();Eigen::Vector2d rhs=Eigen::Vector2d::Zero();
        for(const auto& p:patch){Eigen::Vector3d d=p-mean;cov+=d.head<2>()*d.head<2>().transpose();rhs+=d.head<2>()*d.z();}
        Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> eig(cov/double(patch.size()));
        if(eig.eigenvalues().minCoeff()<.08)continue;
        Eigen::Vector2d slope=cov.ldlt().solve(rhs);if(!slope.allFinite())continue;
        double squared=0;for(const auto& p:patch){Eigen::Vector3d d=p-mean;double r=d.z()-slope.dot(d.head<2>());squared+=r*r;}
        const double angle=std::atan(slope.norm())*180/pi;
        if(std::sqrt(squared/patch.size())<=.15&&angle>=10&&angle<=65)angles.push_back(angle);
    }
    out.samples=angles.size();
    if(angles.size()<100){out.error="穩定自由側坡不足 100 個空間支撐，保留平直料面";return out;}
    out.angle=percentile(angles,.5);out.lowerQuartile=percentile(angles,.25);out.upperQuartile=percentile(angles,.75);
    if(out.upperQuartile-out.lowerQuartile>12){out.error="自由側坡角度分散，保留平直料面";return out;}
    out.valid=true;return out;
}

/**
 * @cond IMPLEMENTATION_NOTES
 * @brief 在平直料面上施加柔性側坡上限，固定實測格與平頂。 / Apply a soft slope limit to a flattened surface while fixing observations and flat tops.
 * @param[in] flat 平直化基準高度（m），列優先、width×height。 / Flattened baseline heights (m), row-major width by height.
 * @param[in] active 與高度陣列等長的有效域遮罩。 / Active-domain mask matching the height array.
 * @param[in] adjustable 與高度陣列等長的可調整補償格遮罩。 / Adjustable estimated-cell mask matching the height array.
 * @param[in] w 格網欄數。 / Number of grid columns.
 * @param[in] h 格網列數。 / Number of grid rows.
 * @param[in] step 格距（m），必須為正有限值。 / Grid spacing (m), positive and finite.
 * @param[in] angle 參考側坡角 5～65°；屬柔性上限。 / Reference flank angle, 5–65 degrees; a soft bound.
 * @return 調整後高度（m）與超限 RMS（m/m）；無效時附 error。 / Adjusted heights (m) and excess RMS (m/m); error on invalid input.
 * @endcond
 */
ReposeSlopeResult limitReposeSlopes(const std::vector<double>& flat,const std::vector<unsigned char>& active,
    const std::vector<unsigned char>& adjustable,size_t w,size_t h,double step,double angle) {
    ReposeSlopeResult out;out.heights=flat;
    if(w<3||h<3||w>1000000/h||flat.size()!=w*h||active.size()!=flat.size()||adjustable.size()!=flat.size()||
       !std::isfinite(step)||step<=0||!std::isfinite(angle)||angle<5||angle>65){out.error="無效安息角格網，保留平直料面";return out;}
    const size_t n=flat.size();const double limit=std::tan(angle*pi/180)*step,weight=32;
    double peak=0;for(size_t i=0;i<n;++i)if(active[i]){if(!std::isfinite(flat[i])){out.error="無效料面高度，保留平直料面";return out;}if(adjustable[i])peak=std::max(peak,flat[i]);}
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 檢查中央差分所需五格是否皆在有效域。 / Check that the five-cell central-difference stencil is active.
     * @param[in] i 有效格網或連通群索引。 / Valid grid or component index.
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return true 表示可計算中央梯度。 / True if the central gradient can be evaluated.
     * @endcond
     */
    auto stencil=[&](size_t i){return i%w>0&&i%w+1<w&&i>=w&&i+w<n&&active[i]&&active[i-1]&&active[i+1]&&active[i-w]&&active[i+w];};
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 計算中央高度差；換算物理坡度時需再除格距。 / Compute central height differences; divide by spacing for physical slopes.
     * @param[in] z 高度或格網高度陣列（m），依型別區分。 / Height or grid-height array (m), as indicated by type.
     * @param[in] i 有效格網或連通群索引。 / Valid grid or component index.
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return XY 中央高度差向量（m）。 / XY central height-difference vector (m).
     * @endcond
     */
    auto gradient=[&](const std::vector<double>& z,size_t i){return Eigen::Vector2d((z[i+1]-z[i-1])*.5,(z[i+w]-z[i-w])*.5);};
    std::vector<int> variable(n,-1);size_t count=0;
    const double topSlope=std::tan(std::min(15.,angle*.5)*pi/180)*step;
    for(size_t i=0;i<n;++i)if(active[i]&&adjustable[i]) {
        // Preserve the already flattened high region, not an assumed crest line.
        bool top=flat[i]>=peak-.001||(flat[i]>=.85*peak&&stencil(i)&&gradient(flat,i).norm()<=topSlope);
        if(top)++out.preservedTopCells;else variable[i]=int(count++);
    }
    std::vector<size_t> centers;
    for(size_t i=0;i<n;++i)if(stencil(i)&&
        (variable[i-1]>=0||variable[i+1]>=0||variable[i-w]>=0||variable[i+w]>=0))centers.push_back(i);
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 計算自由側坡超出參考坡度的 RMS。 / Compute RMS excess above the reference free-flank slope.
     * @param[in] z 高度或格網高度陣列（m），依型別區分。 / Height or grid-height array (m), as indicated by type.
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 超限 RMS（m/m）；無中心格時為 0。 / Excess RMS (m/m), zero without stencil centers.
     * @endcond
     */
    auto excess=[&](const std::vector<double>& z){double sum=0;for(size_t i:centers){double e=std::max(0.,gradient(z,i).norm()-limit)/step;sum+=e*e;}return centers.empty()?0.:std::sqrt(sum/centers.size());};
    out.excessBefore=out.excessAfter=excess(flat);
    for(size_t i:centers)out.constrainedCells+=gradient(flat,i).norm()>limit+1e-6;
    if(!count||!out.constrainedCells){out.valid=true;return out;}
    using Entry=std::pair<size_t,double>;
    std::vector<Eigen::Triplet<double>> base;
    for(size_t i=0;i<n;++i)if(variable[i]>=0)base.emplace_back(variable[i],variable[i],1.);
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 累積線性化坡度限制的稀疏矩陣及可選右手項。 / Accumulate a linearized slope constraint into sparse entries and optional RHS.
     * @param[in,out] entries 接收稀疏矩陣元素。 / Receives sparse matrix entries.
     * @param[in,out] rhs 可選右手項；nullptr 時只建矩陣。 / Optional RHS; null builds only the matrix.
     * @param[in] terms 格索引與線性係數。 / Cell indices and linear coefficients.
     * @param[in] rowWeight 限制項權重。 / Constraint weight.
     * @param[in] target 限制方程的目標值。 / Target value of the constraint equation.
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @par 輸出與副作用 / Output and effects
     * 無回傳值；依上述功能更新捕獲的容器、狀態或繪圖輸出。 / No return value; updates captured containers, state or rendering as described above.
     * @endcond
     */
    auto addRow=[&](std::vector<Eigen::Triplet<double>>& entries,Eigen::VectorXd* rhs,
                    const std::vector<Entry>& terms,double rowWeight,double target=0.){
        for(const auto& a:terms)if(variable[a.first]>=0){int x=variable[a.first];if(rhs)(*rhs)[x]+=rowWeight*a.second*target;
            for(const auto& b:terms)if(variable[b.first]>=0)entries.emplace_back(x,variable[b.first],rowWeight*a.second*b.second);}
    };
    for(size_t i=0;i<n;++i)if(active[i]) {
        if(i%w+1<w&&active[i+1])addRow(base,nullptr,{{i,1},{i+1,-1}},.2);
        if(i+w<n&&active[i+w])addRow(base,nullptr,{{i,1},{i+w,-1}},.2);
    }
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 計算高度偏移、鄰格差及過陡側坡的總能量。 / Evaluate height-change, neighbor-difference and excess-slope energy.
     * @param[in] z 高度或格網高度陣列（m），依型別區分。 / Height or grid-height array (m), as indicated by type.
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 非負目標能量，供回溯接受判斷。 / Nonnegative objective energy used for backtracking.
     * @endcond
     */
    auto energy=[&](const std::vector<double>& z){double e=0;
        for(size_t i=0;i<n;++i)if(active[i]){double d=z[i]-flat[i];if(variable[i]>=0)e+=d*d;
            for(size_t j:{i%w+1<w?i+1:n,i+w<n?i+w:n})if(j<n&&active[j]){double v=d-(z[j]-flat[j]);e+=.2*v*v;}}
        for(size_t i:centers){double v=std::max(0.,gradient(z,i).norm()-limit);e+=weight*v*v;}return e;
    };
    double currentEnergy=energy(out.heights);
    for(int iteration=0;iteration<8;++iteration) {
        auto entries=base;Eigen::VectorXd rhs=Eigen::VectorXd::Zero(Eigen::Index(count));
        for(size_t i:centers){Eigen::Vector2d g=gradient(out.heights,i);double length=g.norm();if(length<=limit+1e-6)continue;
            Eigen::Vector2d direction=g/length;
            std::vector<Entry> terms{{i+1,direction.x()*.5},{i-1,-direction.x()*.5},{i+w,direction.y()*.5},{i-w,-direction.y()*.5}};
            addRow(entries,&rhs,terms,weight,limit-direction.dot(gradient(flat,i)));
        }
        Eigen::SparseMatrix<double> matrix{Eigen::Index(count),Eigen::Index(count)};matrix.setFromTriplets(entries.begin(),entries.end());
        Eigen::ConjugateGradient<Eigen::SparseMatrix<double>,Eigen::Lower|Eigen::Upper,Eigen::IncompleteCholesky<double>> solver;
        solver.setMaxIterations(400);solver.setTolerance(1e-7);solver.compute(matrix);
        if(solver.info()!=Eigen::Success){out.heights=flat;out.error="側坡矩陣分解失敗，保留平直料面";return out;}
        Eigen::VectorXd solution=solver.solve(rhs);
        if(solver.info()!=Eigen::Success||!solution.allFinite()){out.heights=flat;out.error="側坡約束未收斂，保留平直料面";return out;}
        bool improved=false;
        for(double fraction=1.;fraction>=1./64;fraction*=.5) {
            auto candidate=out.heights;
            for(size_t i=0;i<n;++i)if(variable[i]>=0){double target=std::clamp(flat[i]+solution[variable[i]],0.,peak);candidate[i]+=fraction*(target-out.heights[i]);}
            double candidateEnergy=energy(candidate);
            if(candidateEnergy+1e-10<currentEnergy){out.heights=std::move(candidate);currentEnergy=candidateEnergy;improved=true;break;}
        }
        if(!improved)break;
    }
    out.excessAfter=excess(out.heights);out.valid=true;return out;
}
