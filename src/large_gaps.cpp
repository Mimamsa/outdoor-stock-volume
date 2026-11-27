/**
 * @file large_gaps.cpp
 * @brief 補有邊界支撐的封閉大孔。 / Filling supported enclosed large gaps.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#include "large_gaps.h"
#include "roi.h"
#include <Eigen/Sparse>
#include <Eigen/IterativeLinearSolvers>
#include <algorithm>
#include <cmath>
#include <queue>

/**
 * @cond IMPLEMENTATION_NOTES
 * @brief 補有邊界支撐的封閉大孔，遵守隱藏量測及屏障。 / Fill supported enclosed large gaps while respecting hidden measurements and barriers.
 * @param[in] points 完整來源點雲（m），保留供幾何限制，不受預覽抽樣影響。 / Full source cloud (m), retained for geometric constraints and independent of preview sampling.
 * @param[in] roi 地面歸零座標中的有效料堆 ROI。 / Valid pile ROI in the ground-normalized frame.
 * @param[in,out] result 附加有效補點、同步範圍及計數；階段錯誤寫入對應 error 欄位。 / Append accepted estimates and update ranges/counts; stage errors use the corresponding error field.
 * @param[in] maxDistance 距離實測支撐的允許上限（m）。 / Maximum allowed distance from observed support (m).
 * @param[in] blocked XY 硬屏障回呼（m）；true 表示禁止補點。 / XY hard-barrier callback (m); true forbids filling.
 * @param[in] prior XY→基準、下界、上界高度（m）回呼；敏感度非信賴區間。 / XY to baseline/lower/upper height (m) callback; sensitivity is not a confidence interval.
 * @param[in] accept 候選點接受回呼；true 才保留；若有 bool 參數則表示模型主導。 / Candidate acceptance callback; true retains it; an optional bool marks model-dominated support.
 * @par 輸出與副作用 / Output and effects
 * 無回傳值；輸出為上述原地資料更新或物件／繪圖狀態變更。 / No return value; output is the in-place data or object/rendering state update described above.
 * @endcond
 */
void completeLargeGaps(const std::vector<Point>& points,const RoiResult& roi,CompletionResult& result,
    double maxDistance,const std::function<bool(double,double)>& blocked,
    const std::function<std::array<double,3>(double,double)>& prior,
    const std::function<bool(const Point&)>& accept) {
    constexpr double step=.1;
    const double x0=std::floor(std::min(roi.low.x,result.low.x)/step)*step-1;
    const double y0=std::floor(std::min(roi.low.y,result.low.y)/step)*step-1;
    const double wf=std::ceil((std::max(roi.high.x,result.high.x)+1-x0)/step)+1;
    const double hf=std::ceil((std::max(roi.high.y,result.high.y)+1-y0)/step)+1;
    if(!std::isfinite(wf)||!std::isfinite(hf)||wf<3||hf<3||wf*hf>1000000){result.largeGapError="大缺口格網超限，保留既有補償";return;}
    const size_t w=size_t(wf),h=size_t(hf),n=w*h;
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 將 XY 轉為列優先格網索引。 / Map XY to a row-major grid index.
     * @param[in] x X 座標（m）。 / X coordinate (m).
     * @param[in] y Y 座標（m）。 / Y coordinate (m).
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 格網索引；有邊界檢查的版本在域外回傳 -1。 / Grid index; checked variants return -1 outside the grid.
     * @endcond
     */
    auto index=[&](double x,double y)->int {double ix=std::floor((x-x0)/step),iy=std::floor((y-y0)/step);if(ix<0||iy<0||ix>=double(w)||iy>=double(h))return -1;return int(size_t(iy)*w+size_t(ix));};
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 將格網索引轉為格中心 XY。 / Convert a grid index to its center XY.
     * @param[in] i 有效格網或連通群索引。 / Valid grid or component index.
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 格中心座標（m）。 / Cell-center coordinates (m).
     * @endcond
     */
    auto xy=[&](size_t i){return std::array<double,2>{x0+(i%w+.5)*step,y0+(i/w+.5)*step};};
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 取得四連通格網鄰居。 / Get four-connected grid neighbors.
     * @param[in] i 有效格網或連通群索引。 / Valid grid or component index.
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 四個索引，越界鄰居為 -1。 / Four indices with -1 for missing neighbors.
     * @endcond
     */
    auto neighbors=[&](size_t i){return std::array<int,4>{i%w?int(i-1):-1,i%w+1<w?int(i+1):-1,i>=w?int(i-w):-1,i+w<n?int(i+w):-1};};
    /** @brief 單格的量測／累積統計暫存。 / Per-cell measurements or accumulated statistics. */
    struct Cell {std::vector<float> measured;double z=NAN,hidden=NAN;bool hard=false,seen=false;};
    std::vector<Cell> cells(n);
    for(const auto& p:points){int j=index(p.x,p.y);if(j>=0)cells[size_t(j)].measured.push_back(p.z);}
    for(size_t i=0;i<n;++i){auto p=xy(i);auto& c=cells[i];c.hard=blocked(p[0],p[1]);if(c.measured.empty())continue;
        auto limits=std::minmax_element(c.measured.begin(),c.measured.end());
        if(*limits.second-*limits.first>.6){c.hard=true;continue;}
        size_t k=(c.measured.size()-1)*4/5;std::nth_element(c.measured.begin(),c.measured.begin()+k,c.measured.end());
        Point measured{float(p[0]),float(p[1]),c.measured[k]};
        if(measured.z<.25){c.hard=true;continue;}
        // ROI omissions are candidates, never trusted rim anchors. Their raw
        // upper height must agree with the independently solved surface.
        if(roi.contains(measured))c.z=measured.z;else c.hidden=measured.z;
    }
    for(const auto* group:{&result.local,&result.model})for(const auto& p:*group){int j=index(p.x,p.y);if(j>=0){auto& c=cells[size_t(j)];// 已通過獨立插值驗證的 ROI 漏點補償可作凍結邊界，避免重複補同一格。
        // Previously validated estimates over omitted observations form a frozen rim, avoiding duplicate fills.
        if(!c.hard&&(c.measured.empty()||(std::isfinite(c.hidden)&&std::abs(p.z-c.hidden)<=.6)))c.z=p.z;}}
    // Freeze the rim before any new estimate. A component touching a barrier or
    // the exterior is never closed by inventing a convex footprint.
    std::vector<int> variable(n,-1);
    for(size_t seed=0;seed<n;++seed){if(cells[seed].seen||cells[seed].hard||std::isfinite(cells[seed].z))continue;
        std::vector<size_t> patch{seed},rim;cells[seed].seen=true;bool enclosed=true;
        for(size_t k=0;k<patch.size();++k)for(int j:neighbors(patch[k])){
            if(j<0){enclosed=false;continue;}auto& c=cells[size_t(j)];
            if(c.hard){enclosed=false;continue;}
            if(std::isfinite(c.z)){rim.push_back(size_t(j));continue;}
            if(!c.seen){c.seen=true;patch.push_back(size_t(j));}
        }
        if(!enclosed||patch.size()*step*step>100)continue;
        std::sort(rim.begin(),rim.end());rim.erase(std::unique(rim.begin(),rim.end()),rim.end());if(rim.size()<12)continue;
        for(size_t k=0;k<patch.size();++k)variable[patch[k]]=int(k);
        std::vector<int> distance(patch.size(),-1);std::queue<size_t> queue;
        for(size_t k=0;k<patch.size();++k)for(int j:neighbors(patch[k]))if(j>=0&&std::isfinite(cells[size_t(j)].z)){distance[k]=1;queue.push(k);break;}
        while(!queue.empty()){size_t k=queue.front();queue.pop();for(int j:neighbors(patch[k]))if(j>=0&&variable[size_t(j)]>=0){size_t v=size_t(variable[size_t(j)]);if(distance[v]<0){distance[v]=distance[k]+1;queue.push(v);}}}
        bool within=true;for(int d:distance)if(d<0||d*step>maxDistance)within=false;
        if(within){
            std::vector<Eigen::Triplet<double>> entries;entries.reserve(patch.size()*5);
            Eigen::VectorXd rhs=Eigen::VectorXd::Zero(Eigen::Index(patch.size()));
            for(size_t k=0;k<patch.size();++k){entries.emplace_back(int(k),int(k),4.);for(int j:neighbors(patch[k])){
                if(variable[size_t(j)]>=0)entries.emplace_back(int(k),variable[size_t(j)],-1.);
                else {auto p=xy(size_t(j));rhs[Eigen::Index(k)]+=cells[size_t(j)].z-prior(p[0],p[1])[0];}
            }}
            Eigen::SparseMatrix<double> matrix{Eigen::Index(patch.size()),Eigen::Index(patch.size())};matrix.setFromTriplets(entries.begin(),entries.end());
            Eigen::ConjugateGradient<Eigen::SparseMatrix<double>,Eigen::Lower|Eigen::Upper,Eigen::IncompleteCholesky<double>> solver;solver.setMaxIterations(1000);solver.setTolerance(1e-8);solver.compute(matrix);
            Eigen::VectorXd solution;if(solver.info()==Eigen::Success)solution=solver.solve(rhs);
            if(solver.info()==Eigen::Success&&solution.size()==Eigen::Index(patch.size())&&solution.allFinite()){
                // Commit a whole patch only after checking every final height.
                std::vector<Point> pending;std::vector<std::array<float,2>> ranges;bool safe=true;
                for(size_t k=0;k<patch.size();++k){auto p=xy(patch[k]);auto model=prior(p[0],p[1]);double z=model[0]+solution[Eigen::Index(k)];Point point{float(p[0]),float(p[1]),float(z)};
                    if(!std::isfinite(z)||z<.25||(std::isfinite(cells[patch[k]].hidden)&&std::abs(z-cells[patch[k]].hidden)>.6)||!accept(point)){safe=false;break;}
                    pending.push_back(point);ranges.push_back({float(std::min(z,model[1]+solution[Eigen::Index(k)])),float(std::max(z,model[2]+solution[Eigen::Index(k)]))});
                }
                if(safe){for(const auto& p:pending){result.low={std::min(result.low.x,p.x),std::min(result.low.y,p.y),std::min(result.low.z,p.z)};result.high={std::max(result.high.x,p.x),std::max(result.high.y,p.y),std::max(result.high.z,p.z)};}
                    ++result.largeGapPatches;result.largeGapPoints+=pending.size();result.largeGapArea+=pending.size()*step*step;result.model.insert(result.model.end(),pending.begin(),pending.end());result.modelHeightRange.insert(result.modelHeightRange.end(),ranges.begin(),ranges.end());}
            }else result.largeGapError="部分大缺口曲面未收斂，保留原缺口";
        }
        for(size_t i:patch)variable[i]=-1;
    }
}
