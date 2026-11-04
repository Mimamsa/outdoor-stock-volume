/**
 * @file small_gaps_test.cpp
 * @brief 合成回歸測試：使用凍結支點補局部小孔。 / Local small-gap filling with frozen anchors. Test fixtures and assertions.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#include "small_gaps.h"
#include "roi.h"
#include "walls.h"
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
static double height(double x,double y){return 3+.4*x+.2*y;}
/**
 * @brief 建立具有可控制缺測或幾何變換的合成點雲。 / Build a synthetic cloud with controlled missing data or geometric transforms.
 * @param[in] hole 合成圓形缺孔半徑（m）。 / Synthetic circular hole radius (m).
 * @return 合成測試資料；不讀寫驗證點雲。 / Synthetic test data without reading or writing validation scans.
 */
static std::vector<Point> scene(double hole) {
    std::vector<Point> p;
    for(int x=-20;x<20;++x)for(int y=-20;y<20;++y){double px=x*.1+.02,py=y*.1+.03;if(std::hypot(px,py)>=hole)p.push_back({float(px),float(py),float(height(px,py)),9});}
    return p;
}
/**
 * @brief 建立對應合成場景的測試 ROI。 / Construct the test ROI for the synthetic scene.
 * @par 輸入 / Input
 * 無顯式參數；成員函數讀取目前物件狀態。 / No explicit parameters; methods use current object state.
 * @return 合成測試資料；不讀寫驗證點雲。 / Synthetic test data without reading or writing validation scans.
 */
static RoiResult roiFor(){RoiResult r;r.valid=true;r.x0=r.y0=-2;r.width=r.height=8;r.cellSize=.5;r.mask.assign(64,1);r.low={-2,-2,1};r.high={2,2,5};return r;}
/**
 * @brief 建立尚未補洞的有效補償結果。 / Construct a valid completion result before gap filling.
 * @param[in] roi 地面歸零座標中的有效料堆 ROI。 / Valid pile ROI in the ground-normalized frame.
 * @return 合成測試資料；不讀寫驗證點雲。 / Synthetic test data without reading or writing validation scans.
 */
static CompletionResult initial(const RoiResult& roi){CompletionResult r;r.low=roi.low;r.high=roi.high;r.valid=true;return r;}
/**
 * @brief 執行 small_gaps 模組的合成回歸測試，失敗時印出原因。 / Run synthetic regression checks for small_gaps, printing the failure reason.
 * @par 輸入 / Input
 * 無顯式參數；成員函數讀取目前物件狀態。 / No explicit parameters; methods use current object state.
 * @return 0 表示全部斷言通過；1 表示捕捉到測試失敗。 / Zero if all assertions pass; one for a caught test failure.
 */
int main(){try {
    auto roi=roiFor();auto points=scene(.24),original=points;auto result=initial(roi);
    completeSmallGaps(points,roi,result,
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 測試用無屏障回呼，允許所有 XY。 / Test callback with no XY barriers.
     * @par 輸入與捕獲 / Input and captures
     * 未命名參數由回呼協定傳入，本實作不使用；捕獲值提供目前函數作用域的設定與狀態。 / unnamed callback arguments are unused; captures provide settings and state from the enclosing scope.
     * @return 固定 false。 / Always false.
     * @endcond
     */
    [](double,double){return false;},
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 測試用候選接受回呼，不增加額外限制。 / Test acceptance callback without additional restrictions.
     * @par 輸入與捕獲 / Input and captures
     * 未命名參數由回呼協定傳入，本實作不使用；捕獲值提供目前函數作用域的設定與狀態。 / unnamed callback arguments are unused; captures provide settings and state from the enclosing scope.
     * @return 固定 true。 / Always true.
     * @endcond
     */
    [](const Point&,bool){return true;});
    require(result.smallGapLocalPoints>10&&result.smallGapModelPoints==0,"recover small measured-surface holes at 0.1 m");
    std::set<std::pair<int,int>> occupied;
    for(const auto& p:points)occupied.insert({int(std::floor(p.x/.1)),int(std::floor(p.y/.1))});
    for(const auto& p:result.local){require(!occupied.count({int(std::floor(p.x/.1)),int(std::floor(p.y/.1))}),"never replace occupied fine measurement cell");require(std::abs(p.z-height(p.x,p.y))<1e-4&&std::isnan(p.intensity),"local fit follows tilted surface without inventing intensity");}
    for(size_t i=0;i<points.size();++i)require(points[i].x==original[i].x&&points[i].y==original[i].y&&points[i].z==original[i].z&&points[i].intensity==original[i].intensity,"small gap pass preserves measurements");
    auto large=scene(1.1);auto largeResult=initial(roi);completeSmallGaps(large,roi,largeResult,
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 測試用無屏障回呼，允許所有 XY。 / Test callback with no XY barriers.
     * @par 輸入與捕獲 / Input and captures
     * 未命名參數由回呼協定傳入，本實作不使用；捕獲值提供目前函數作用域的設定與狀態。 / unnamed callback arguments are unused; captures provide settings and state from the enclosing scope.
     * @return 固定 false。 / Always false.
     * @endcond
     */
    [](double,double){return false;},
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 測試用候選接受回呼，不增加額外限制。 / Test acceptance callback without additional restrictions.
     * @par 輸入與捕獲 / Input and captures
     * 未命名參數由回呼協定傳入，本實作不使用；捕獲值提供目前函數作用域的設定與狀態。 / unnamed callback arguments are unused; captures provide settings and state from the enclosing scope.
     * @return 固定 true。 / Always true.
     * @endcond
     */
    [](const Point&,bool){return true;});
    for(const auto& p:largeResult.local)require(std::hypot(p.x,p.y)>.3,"new estimates do not recursively grow into unsupported large gaps");
    auto object=initial(roi);
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 查詢本階段禁止補點的 XY 區域。 / Query XY locations forbidden for this filling stage.
     * @param[in] x X 座標（m）。 / X coordinate (m).
     * @param[in] y Y 座標（m）。 / Y coordinate (m).
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return true 表示候選位置受阻擋。 / True if the candidate location is blocked.
     * @endcond
     */
    auto blocked=[](double x,double y){return std::hypot(x,y)<.4;};completeSmallGaps(points,roi,object,blocked,
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 測試用候選接受回呼，不增加額外限制。 / Test acceptance callback without additional restrictions.
     * @par 輸入與捕獲 / Input and captures
     * 未命名參數由回呼協定傳入，本實作不使用；捕獲值提供目前函數作用域的設定與狀態。 / unnamed callback arguments are unused; captures provide settings and state from the enclosing scope.
     * @return 固定 true。 / Always true.
     * @endcond
     */
    [](const Point&,bool){return true;});
    require(object.local.empty()&&object.model.empty(),"hard object footprint remains unfilled even when enclosed");
    WallReport wall;wall.strips.push_back({{1,0,0,0},-2,2,0,5});auto walled=initial(roi);
    completeSmallGaps(points,roi,walled,
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 以測試指定幾何條件判斷位置或點的成員資格。 / Test point/location membership using the synthetic geometric condition.
     * @param[in] x X 座標（m）。 / X coordinate (m).
     * @par 輸入與捕獲 / Input and captures
     * 未命名參數由回呼協定傳入，本實作不使用；捕獲值提供目前函數作用域的設定與狀態。 / unnamed callback arguments are unused; captures provide settings and state from the enclosing scope.
     * @return 符合此回呼所列幾何條件時為 true。 / True when the callback geometry condition holds.
     * @endcond
     */
    [](double x,double){return std::abs(x)<.11;},
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 以測試指定幾何條件判斷位置或點的成員資格。 / Test point/location membership using the synthetic geometric condition.
     * @param[in] p 輸入點或點雲（m）。 / Input point or point cloud (m).
     * @par 輸入與捕獲 / Input and captures
     * 未命名參數由回呼協定傳入，本實作不使用；捕獲值提供目前函數作用域的設定與狀態。 / unnamed callback arguments are unused; captures provide settings and state from the enclosing scope.
     * @return 符合此回呼所列幾何條件時為 true。 / True when the callback geometry condition holds.
     * @endcond
     */
    [&](const Point& p,bool){return !wall.blocksSurface(-2,0,p);});
    for(const auto& p:walled.local)require(p.x<-.1,"small gap interpolation cannot cross finite wall");
    auto ground=points;ground.push_back({.02f,.03f,0,9});auto grounded=initial(roi);completeSmallGaps(ground,roi,grounded,
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 測試用無屏障回呼，允許所有 XY。 / Test callback with no XY barriers.
     * @par 輸入與捕獲 / Input and captures
     * 未命名參數由回呼協定傳入，本實作不使用；捕獲值提供目前函數作用域的設定與狀態。 / unnamed callback arguments are unused; captures provide settings and state from the enclosing scope.
     * @return 固定 false。 / Always false.
     * @endcond
     */
    [](double,double){return false;},
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 測試用候選接受回呼，不增加額外限制。 / Test acceptance callback without additional restrictions.
     * @par 輸入與捕獲 / Input and captures
     * 未命名參數由回呼協定傳入，本實作不使用；捕獲值提供目前函數作用域的設定與狀態。 / unnamed callback arguments are unused; captures provide settings and state from the enclosing scope.
     * @return 固定 true。 / Always true.
     * @endcond
     */
    [](const Point&,bool){return true;});
    for(const auto& p:grounded.local)require(!(p.x>=0&&p.x<.1&&p.y>=0&&p.y<.1),"observed ground cannot be overwritten");
    auto model=initial(roi);
    for(int x=-8;x<8;++x)for(int y=-8;y<8;++y){double px=x*.25+.125,py=y*.25+.125;model.model.push_back({float(px),float(py),float(height(px,py))});model.modelHeightRange.push_back({float(height(px,py)-.4),float(height(px,py)+.5)});}
    auto base=model.model.size();completeSmallGaps({},roi,model,
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 測試用無屏障回呼，允許所有 XY。 / Test callback with no XY barriers.
     * @par 輸入與捕獲 / Input and captures
     * 未命名參數由回呼協定傳入，本實作不使用；捕獲值提供目前函數作用域的設定與狀態。 / unnamed callback arguments are unused; captures provide settings and state from the enclosing scope.
     * @return 固定 false。 / Always false.
     * @endcond
     */
    [](double,double){return false;},
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 測試用候選接受回呼，不增加額外限制。 / Test acceptance callback without additional restrictions.
     * @par 輸入與捕獲 / Input and captures
     * 未命名參數由回呼協定傳入，本實作不使用；捕獲值提供目前函數作用域的設定與狀態。 / unnamed callback arguments are unused; captures provide settings and state from the enclosing scope.
     * @return 固定 true。 / Always true.
     * @endcond
     */
    [](const Point&,bool){return true;});
    require(model.smallGapLocalPoints==0&&model.smallGapModelPoints>100&&model.model.size()>base,"fine interpolation on inferred surface stays model-classified");
    require(model.modelHeightRange.size()==model.model.size(),"fine model points preserve one sensitivity range per estimate");
    std::cout<<"Small gaps: "<<result.smallGapLocalPoints<<" measured-supported and "<<model.smallGapModelPoints<<" model-supported fine points\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
