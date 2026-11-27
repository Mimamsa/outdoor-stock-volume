/**
 * @file large_gaps_test.cpp
 * @brief 合成回歸測試：補有邊界支撐的封閉大孔。 / Filling supported enclosed large gaps. Test fixtures and assertions.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#include "large_gaps.h"
#include "roi.h"
#include <cmath>
#include <iostream>
#include <set>
#include <stdexcept>
/**
 * @brief 驗證測試條件，失敗時以訊息拋出例外。 / Assert a test condition and throw with its message on failure.
 * @param[in] ok 斷言必須成立的條件。 / Condition that must hold.
 * @param[in] message 斷言失敗時的訊息。 / Message used on assertion failure.
 * @par 輸出與副作用 / Output and effects
 * 條件不成立時拋出 std::runtime_error；成功時無回傳值。 / Throws std::runtime_error on failure; otherwise no return value.
 */
static void require(bool ok,const char* message){if(!ok)throw std::runtime_error(message);}
/**
 * @brief 計算合成料面的已知高度，供回歸測試比較。 / Evaluate the known synthetic surface height for regression checks.
 * @param[in] x 查詢 X 座標（m）。 / Query X coordinate (m).
 * @param[in] y 查詢 Y 座標（m）。 / Query Y coordinate (m).
 * @return 合成料面高度（m）。 / Synthetic surface height (m).
 */
static double height(double x,double y){return 5-.15*(x*x+y*y)+.2*x;}
/**
 * @brief 執行 large_gaps 模組的合成回歸測試，失敗時印出原因。 / Run synthetic regression checks for large_gaps, printing the failure reason.
 * @par 輸入 / Input
 * 無顯式參數；成員函數讀取目前物件狀態。 / No explicit parameters; methods use current object state.
 * @return 0 表示全部斷言通過；1 表示捕捉到測試失敗。 / Zero if all assertions pass; one for a caught test failure.
 */
int main(){try {
    RoiResult roi;roi.valid=true;roi.x0=roi.y0=-3;roi.width=roi.height=12;roi.cellSize=.5;roi.mask.assign(144,1);roi.low={-3,-3,1};roi.high={3,3,6};
    std::vector<Point> points;
    for(int x=-30;x<30;++x)for(int y=-30;y<30;++y){double px=x*.1+.05,py=y*.1+.05;if(std::hypot(px,py)>1.3)points.push_back({float(px),float(py),float(height(px,py))});}
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 建立使用相同測試範圍的初始補償結果。 / Create an initial completion result over the shared test bounds.
     * @par 輸入與捕獲 / Input and captures
     * 無顯式參數；捕獲值提供目前函數作用域的設定與狀態。 / No explicit parameters; captures provide settings and state from the enclosing scope.
     * @return 尚未補洞的結果。 / Result before filling gaps.
     * @endcond
     */
    auto initial=[&](){CompletionResult r;r.low=roi.low;r.high=roi.high;return r;};
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 提供合成料面的先驗及上下界。 / Provide a synthetic surface prior and its bounds.
     * @param[in] x X 座標（m）。 / X coordinate (m).
     * @param[in] y Y 座標（m）。 / Y coordinate (m).
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 基準、下界及上界高度（m）。 / Baseline, lower and upper heights (m).
     * @endcond
     */
    auto prior=[](double x,double y){double z=height(x,y)-.3;return std::array<double,3>{z,z-.4,z+.6};};
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 使用固定測試先驗與指定屏障執行大洞補償。 / Run large-gap completion with the test prior and supplied barrier.
     * @param[in] p 輸入點或點雲（m）。 / Input point or point cloud (m).
     * @param[in,out] r ROI 或補償結果，依參數型別區分。 / ROI or completion result, as indicated by type.
     * @param[in] distance 最大補償距離（m）。 / Maximum filling distance (m).
     * @param[in] block XY 屏障回呼，true 禁止補點。 / XY barrier callback, true forbids filling.
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @par 輸出與副作用 / Output and effects
     * 無回傳值；依上述功能更新捕獲的容器、狀態或繪圖輸出。 / No return value; updates captured containers, state or rendering as described above.
     * @endcond
     */
    auto fill=[&](const std::vector<Point>& p,CompletionResult& r,double distance,const std::function<bool(double,double)>& block){completeLargeGaps(p,roi,r,distance,block,prior,
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 測試用候選接受回呼，不增加額外限制。 / Test acceptance callback without additional restrictions.
     * @par 輸入與捕獲 / Input and captures
     * 未命名參數由回呼協定傳入，本實作不使用；捕獲值提供目前函數作用域的設定與狀態。 / unnamed callback arguments are unused; captures provide settings and state from the enclosing scope.
     * @return 固定 true。 / Always true.
     * @endcond
     */
    [](const Point&){return true;});};
    auto result=initial();fill(points,result,20,
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 測試用無屏障回呼，允許所有 XY。 / Test callback with no XY barriers.
     * @par 輸入與捕獲 / Input and captures
     * 未命名參數由回呼協定傳入，本實作不使用；捕獲值提供目前函數作用域的設定與狀態。 / unnamed callback arguments are unused; captures provide settings and state from the enclosing scope.
     * @return 固定 false。 / Always false.
     * @endcond
     */
    [](double,double){return false;});
    require(result.largeGapPoints>500&&result.largeGapPatches==1,"fill enclosed multi-meter hole as a single frozen-rim patch");
    require(result.model.size()==result.modelHeightRange.size()&&result.local.empty(),"large gaps are model estimates with matching sensitivity ranges");
    std::set<std::pair<int,int>> occupied;for(auto& p:points)occupied.insert({int(std::floor(p.x/.1)),int(std::floor(p.y/.1))});
    for(auto& p:result.model){require(std::abs(p.z-height(p.x,p.y))<1e-4,"harmonic residual matches curved prior and measured rim");require(!occupied.count({int(std::floor(p.x/.1)),int(std::floor(p.y/.1))}),"never overwrite measured fine cells");}
    auto sparse=points;sparse.push_back({.05f,.05f,float(height(.05,.05))});
    auto masked=roi;masked.mask[6*12+6]=0;auto recovered=initial();
    completeLargeGaps(sparse,masked,recovered,20,
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 測試用無屏障回呼，允許所有 XY。 / Test callback with no XY barriers.
     * @par 輸入與捕獲 / Input and captures
     * 未命名參數由回呼協定傳入，本實作不使用；捕獲值提供目前函數作用域的設定與狀態。 / unnamed callback arguments are unused; captures provide settings and state from the enclosing scope.
     * @return 固定 false。 / Always false.
     * @endcond
     */
    [](double,double){return false;},prior,
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 測試用候選接受回呼，不增加額外限制。 / Test acceptance callback without additional restrictions.
     * @par 輸入與捕獲 / Input and captures
     * 未命名參數由回呼協定傳入，本實作不使用；捕獲值提供目前函數作用域的設定與狀態。 / unnamed callback arguments are unused; captures provide settings and state from the enclosing scope.
     * @return 固定 true。 / Always true.
     * @endcond
     */
    [](const Point&){return true;});
    require(recovered.largeGapPoints>500,"enclosed ROI omission may be estimated when hidden measurement agrees with solved surface");
    auto frozen=initial();frozen.model.push_back({.05f,.05f,float(height(.05,.05))});frozen.modelHeightRange.push_back({4,6});
    completeLargeGaps(sparse,masked,frozen,20,
    /** @cond LOCAL_CALLBACKS
     * @brief 測試中不增加 XY 屏障。 / No additional test barrier.
     * @return false，允許查詢位置。 / False, permitting the location.
     * @endcond
     */
    [](double,double){return false;},prior,
    /** @cond LOCAL_CALLBACKS
     * @brief 測試中允許候選補點。 / Permit test estimates.
     * @return true，保留候選。 / True, retaining candidates.
     * @endcond
     */
    [](const Point&){return true;});
    size_t frozenCount=0;for(const auto& p:frozen.model)if(p.x>=0&&p.x<.1&&p.y>=0&&p.y<.1)++frozenCount;
    require(frozen.largeGapPoints>400&&frozenCount==1,"validated estimate over an omitted observation remains a frozen nonduplicate rim");
    sparse.back().z=2;auto disagree=initial();completeLargeGaps(sparse,masked,disagree,20,
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 測試用無屏障回呼，允許所有 XY。 / Test callback with no XY barriers.
     * @par 輸入與捕獲 / Input and captures
     * 未命名參數由回呼協定傳入，本實作不使用；捕獲值提供目前函數作用域的設定與狀態。 / unnamed callback arguments are unused; captures provide settings and state from the enclosing scope.
     * @return 固定 false。 / Always false.
     * @endcond
     */
    [](double,double){return false;},prior,
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 測試用候選接受回呼，不增加額外限制。 / Test acceptance callback without additional restrictions.
     * @par 輸入與捕獲 / Input and captures
     * 未命名參數由回呼協定傳入，本實作不使用；捕獲值提供目前函數作用域的設定與狀態。 / unnamed callback arguments are unused; captures provide settings and state from the enclosing scope.
     * @return 固定 true。 / Always true.
     * @endcond
     */
    [](const Point&){return true;});
    require(disagree.model.empty(),"hidden observations inconsistent with the solved surface veto the entire patch");
    auto object=initial();fill(points,object,20,
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 以測試指定幾何條件判斷位置或點的成員資格。 / Test point/location membership using the synthetic geometric condition.
     * @param[in] x X 座標（m）。 / X coordinate (m).
     * @param[in] y Y 座標（m）。 / Y coordinate (m).
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 符合此回呼所列幾何條件時為 true。 / True when the callback geometry condition holds.
     * @endcond
     */
    [](double x,double y){return std::hypot(x,y)<.2;});require(object.model.empty(),"enclosed excluded footprint cannot be sealed over");
    auto groundPoints=points;groundPoints.push_back({.05f,.05f,0});auto ground=initial();fill(groundPoints,ground,20,
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 測試用無屏障回呼，允許所有 XY。 / Test callback with no XY barriers.
     * @par 輸入與捕獲 / Input and captures
     * 未命名參數由回呼協定傳入，本實作不使用；捕獲值提供目前函數作用域的設定與狀態。 / unnamed callback arguments are unused; captures provide settings and state from the enclosing scope.
     * @return 固定 false。 / Always false.
     * @endcond
     */
    [](double,double){return false;});require(ground.model.empty(),"known ground opens hole to hard barrier");
    auto limited=initial();fill(points,limited,.3,
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 測試用無屏障回呼，允許所有 XY。 / Test callback with no XY barriers.
     * @par 輸入與捕獲 / Input and captures
     * 未命名參數由回呼協定傳入，本實作不使用；捕獲值提供目前函數作用域的設定與狀態。 / unnamed callback arguments are unused; captures provide settings and state from the enclosing scope.
     * @return 固定 false。 / Always false.
     * @endcond
     */
    [](double,double){return false;});require(limited.model.empty(),"respect maximum unsupported distance");
    auto openPoints=points;openPoints.erase(std::remove_if(openPoints.begin(),openPoints.end(),
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 以測試指定幾何條件判斷位置或點的成員資格。 / Test point/location membership using the synthetic geometric condition.
     * @param[in] p 輸入點或點雲（m）。 / Input point or point cloud (m).
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 符合此回呼所列幾何條件時為 true。 / True when the callback geometry condition holds.
     * @endcond
     */
    [](const Point& p){return p.x>0&&std::abs(p.y)<.16;}),openPoints.end());auto open=initial();fill(openPoints,open,20,
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 測試用無屏障回呼，允許所有 XY。 / Test callback with no XY barriers.
     * @par 輸入與捕獲 / Input and captures
     * 未命名參數由回呼協定傳入，本實作不使用；捕獲值提供目前函數作用域的設定與狀態。 / unnamed callback arguments are unused; captures provide settings and state from the enclosing scope.
     * @return 固定 false。 / Always false.
     * @endcond
     */
    [](double,double){return false;});require(open.model.empty(),"do not close holes connected to exterior");
    auto rejected=initial();completeLargeGaps(points,roi,rejected,20,
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 測試用無屏障回呼，允許所有 XY。 / Test callback with no XY barriers.
     * @par 輸入與捕獲 / Input and captures
     * 未命名參數由回呼協定傳入，本實作不使用；捕獲值提供目前函數作用域的設定與狀態。 / unnamed callback arguments are unused; captures provide settings and state from the enclosing scope.
     * @return 固定 false。 / Always false.
     * @endcond
     */
    [](double,double){return false;},prior,
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 以測試指定幾何條件判斷位置或點的成員資格。 / Test point/location membership using the synthetic geometric condition.
     * @param[in] p 輸入點或點雲（m）。 / Input point or point cloud (m).
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 符合此回呼所列幾何條件時為 true。 / True when the callback geometry condition holds.
     * @endcond
     */
    [](const Point& p){return p.x<0;});require(rejected.model.empty(),"failed final wall/height check rejects entire patch");
    std::cout<<"Enclosed large hole: "<<result.largeGapPoints<<" points, "<<result.largeGapArea<<" m2\n";
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
