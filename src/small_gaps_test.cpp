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
#include <algorithm>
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
/** @brief 測試用無屏障回呼。 / Test callback without barriers.
 * @param[in] x X（m），未使用。 / X (m), unused.
 * @param[in] y Y（m），未使用。 / Y (m), unused.
 * @return false，允許查詢位置。 / False, permitting the location.
 */
static bool noBarrier(double x,double y){(void)x;(void)y;return false;}
/** @brief 測試用候選接受回呼。 / Test candidate acceptance.
 * @param[in] point 候選點（m），未使用。 / Candidate (m), unused.
 * @param[in] model 模型分類，未使用。 / Model classification, unused.
 * @return true，保留測試候選。 / True, retaining the test candidate.
 */
static bool allowEstimate(const Point& point,bool model){(void)point;(void)model;return true;}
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
    // ROI 漏掉的完整量測片段不能充當自己的支點，須由外圈獨立重建。
    // An omitted measured patch must be reconstructed independently from the visible rim.
    auto omittedRoi=roiFor();for(int y=2;y<6;++y)for(int x=2;x<6;++x)omittedRoi.mask[size_t(y)*8+size_t(x)]=0;
    auto omittedPoints=scene(0),omittedOriginal=omittedPoints;auto omitted=initial(omittedRoi);
    completeSmallGaps(omittedPoints,omittedRoi,omitted,noBarrier,allowEstimate);
    require(omitted.model.size()>300,"recover a two-meter omitted patch using independent surrounding surface");
    require(omitted.model.size()==omitted.modelHeightRange.size(),"omitted patch keeps model sensitivity ranges aligned");
    for(const auto& p:omitted.model){require(!omittedRoi.contains(p),"retained measured cells are never duplicated");require(std::abs(p.z-height(p.x,p.y))<1e-4&&std::isnan(p.intensity),"omitted patch is an interpolated model, not a copied observation");}
    for(size_t i=0;i<omittedPoints.size();++i)require(omittedPoints[i].x==omittedOriginal[i].x&&omittedPoints[i].y==omittedOriginal[i].y&&omittedPoints[i].z==omittedOriginal[i].z&&omittedPoints[i].intensity==omittedOriginal[i].intensity,"omitted observations stay unchanged");
    auto interrupted=scene(0);interrupted.erase(std::remove_if(interrupted.begin(),interrupted.end(),
    /** @cond LOCAL_CALLBACKS
     * @brief 留下外圈可見料面及中心一個漏點。 / Retain the visible rim and one central omitted point.
     * @param[in] p 候選量測（m）。 / Candidate measurement (m).
     * @return true 表示移除中央片段中非中心的量測。 / True removes noncentral observations from the patch.
     * @endcond
     */
    [&](const Point& p){return !omittedRoi.contains(p)&&!(p.x>=0&&p.x<.1&&p.y>=0&&p.y<.1);}),interrupted.end());
    auto connected=initial(omittedRoi);completeSmallGaps(interrupted,omittedRoi,connected,noBarrier,allowEstimate);
    bool bridge=false;for(const auto& p:connected.model)if(p.x>=.3&&p.x<.4&&p.y>=.3&&p.y<.4)bridge=true;
    require(bridge,"bounded independent interpolation also bridges empty cells beside omitted observations");
    auto conflicting=omittedPoints;for(auto& p:conflicting)if(!omittedRoi.contains(p))p.z+=1.;
    auto conflict=initial(omittedRoi);completeSmallGaps(conflicting,omittedRoi,conflict,noBarrier,allowEstimate);
    require(conflict.model.empty(),"hidden observations cannot pull the independent surface toward inconsistent heights");
    auto omittedBlocked=initial(omittedRoi);completeSmallGaps(omittedPoints,omittedRoi,omittedBlocked,blocked,allowEstimate);
    for(const auto& p:omittedBlocked.model)require(!blocked(p.x,p.y),"omitted repair respects object and wall footprints");
    auto protectedPoints=omittedPoints;protectedPoints.push_back({.02f,.03f,0,9});protectedPoints.push_back({-.08f,.03f,6,9});
    auto protectedResult=initial(omittedRoi);completeSmallGaps(protectedPoints,omittedRoi,protectedResult,noBarrier,allowEstimate);
    for(const auto& p:protectedResult.model)require(!(p.x>=-.1&&p.x<.1&&p.y>=0&&p.y<.1),"ground and multi-height hidden cells remain protected");
    auto occupiedModel=initial(omittedRoi);occupiedModel.model.push_back({.05f,.05f,float(height(.05,.05))});occupiedModel.modelHeightRange.push_back({2,4});
    completeSmallGaps(omittedPoints,omittedRoi,occupiedModel,noBarrier,allowEstimate);
    size_t centerCount=0;for(const auto& p:occupiedModel.model)if(p.x>=0&&p.x<.1&&p.y>=0&&p.y<.1)++centerCount;
    require(centerCount==1,"preexisting model cells are not duplicated when observations were omitted");
    auto unsupported=initial(omittedRoi);std::vector<Point> hiddenOnly;
    for(const auto& p:omittedPoints)if(!omittedRoi.contains(p))hiddenOnly.push_back(p);
    completeSmallGaps(hiddenOnly,omittedRoi,unsupported,noBarrier,allowEstimate);
    require(unsupported.model.empty()&&unsupported.local.empty(),"omitted points never seed or recursively grow their own estimates");
    std::cout<<"Small gaps: "<<result.smallGapLocalPoints<<" measured-supported and "<<model.smallGapModelPoints<<" model-supported fine points\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
