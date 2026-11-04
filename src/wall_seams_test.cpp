/**
 * @file wall_seams_test.cpp
 * @brief 合成回歸測試：遵守牆面阻隔的實測與模型料面接縫補償。 / Wall-aware bridging of measured/model surface seams. Test fixtures and assertions.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#include "wall_seams.h"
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
static double surface(double x,double y){return 3+.25*x+.15*y;}
/**
 * @brief 執行 wall_seams 模組的合成回歸測試，失敗時印出原因。 / Run synthetic regression checks for wall_seams, printing the failure reason.
 * @par 輸入 / Input
 * 無顯式參數；成員函數讀取目前物件狀態。 / No explicit parameters; methods use current object state.
 * @return 0 表示全部斷言通過；1 表示捕捉到測試失敗。 / Zero if all assertions pass; one for a caught test failure.
 */
int main(){try {
    RoiResult roi;roi.valid=true;roi.x0=-3;roi.y0=0;roi.cellSize=.5;roi.width=12;roi.height=6;roi.mask.assign(72,1);roi.low={-3,0,1};roi.high={3,3,5};
    WallReport walls;walls.strips.push_back({{0,1,0,0},-3,3,0,5});
    std::vector<Point> measured;CompletionResult base;base.low=roi.low;base.high=roi.high;
    for(int x=-25;x<25;++x)for(int y=1;y<25;++y){double px=x*.1+.05,py=y*.1+.05;Point p{float(px),float(py),float(surface(px,py))};
        if(px<-.35)measured.push_back(p);else if(px>.35){base.model.push_back(p);base.modelHeightRange.push_back({p.z-.3f,p.z+.4f});}
    }
    auto result=base;completeWallSeams(measured,roi,walls,result,
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 測試用無屏障回呼，允許所有 XY。 / Test callback with no XY barriers.
     * @par 輸入與捕獲 / Input and captures
     * 未命名參數由回呼協定傳入，本實作不使用；捕獲值提供目前函數作用域的設定與狀態。 / unnamed callback arguments are unused; captures provide settings and state from the enclosing scope.
     * @return 固定 false。 / Always false.
     * @endcond
     */
    [](double,double){return false;});
    require(result.wallSeamPoints>100,"bridge open wall-side seam between measured and model surfaces");
    size_t close=0;std::set<std::pair<int,int>> occupied;for(const auto& p:measured)occupied.insert({int(std::floor(p.x/.1)),int(std::floor(p.y/.1))});for(const auto& p:base.model)occupied.insert({int(std::floor(p.x/.1)),int(std::floor(p.y/.1))});
    for(size_t k=base.model.size();k<result.model.size();++k){const auto& p=result.model[k];require(std::abs(p.z-surface(p.x,p.y))<1e-4,"seam joins analytic tilted surface");require(!occupied.count({int(std::floor(p.x/.1)),int(std::floor(p.y/.1))}),"preserve existing rendered cells");require(p.y>walls.tolerance&&std::isnan(p.intensity),"never fill observed wall tolerance band or invent intensity");close+=p.y<.4;}
    require(close>0&&result.modelHeightRange.size()==result.model.size(),"repair open wall edge with matching model ranges");
    auto withoutMeasured=base;completeWallSeams({},roi,walls,withoutMeasured,
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 測試用無屏障回呼，允許所有 XY。 / Test callback with no XY barriers.
     * @par 輸入與捕獲 / Input and captures
     * 未命名參數由回呼協定傳入，本實作不使用；捕獲值提供目前函數作用域的設定與狀態。 / unnamed callback arguments are unused; captures provide settings and state from the enclosing scope.
     * @return 固定 false。 / Always false.
     * @endcond
     */
    [](double,double){return false;});require(withoutMeasured.wallSeamPoints==0,"model-only boundary cannot grow toward wall");
    auto blocked=base;completeWallSeams(measured,roi,walls,blocked,
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 以測試指定幾何條件判斷位置或點的成員資格。 / Test point/location membership using the synthetic geometric condition.
     * @param[in] x X 座標（m）。 / X coordinate (m).
     * @par 輸入與捕獲 / Input and captures
     * 未命名參數由回呼協定傳入，本實作不使用；捕獲值提供目前函數作用域的設定與狀態。 / unnamed callback arguments are unused; captures provide settings and state from the enclosing scope.
     * @return 符合此回呼所列幾何條件時為 true。 / True when the callback geometry condition holds.
     * @endcond
     */
    [](double x,double){return std::abs(x)<.36;});require(blocked.wallSeamPoints==0,"preserve object/ground/distance exclusions");
    auto ground=measured;ground.push_back({.05f,.25f,0});auto groundResult=base;completeWallSeams(ground,roi,walls,groundResult,
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 測試用無屏障回呼，允許所有 XY。 / Test callback with no XY barriers.
     * @par 輸入與捕獲 / Input and captures
     * 未命名參數由回呼協定傳入，本實作不使用；捕獲值提供目前函數作用域的設定與狀態。 / unnamed callback arguments are unused; captures provide settings and state from the enclosing scope.
     * @return 固定 false。 / Always false.
     * @endcond
     */
    [](double,double){return false;});for(size_t k=base.model.size();k<groundResult.model.size();++k){const auto& p=groundResult.model[k];require(!(p.x>0&&p.x<.1&&p.y>.2&&p.y<.3),"never fill known ground cell");}
    auto divided=walls;divided.strips.push_back({{1,0,.05,0},0,3,0,5,true});auto crossing=base;completeWallSeams(measured,roi,divided,crossing,
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 測試用無屏障回呼，允許所有 XY。 / Test callback with no XY barriers.
     * @par 輸入與捕獲 / Input and captures
     * 未命名參數由回呼協定傳入，本實作不使用；捕獲值提供目前函數作用域的設定與狀態。 / unnamed callback arguments are unused; captures provide settings and state from the enclosing scope.
     * @return 固定 false。 / Always false.
     * @endcond
     */
    [](double,double){return false;});require(crossing.wallSeamPoints==0,"tilted inferred wall separating real and model forbids 3-D seam bridge");
    auto remote=walls;remote.strips[0].plane[3]=10;auto far=base;completeWallSeams(measured,roi,remote,far,
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 測試用無屏障回呼，允許所有 XY。 / Test callback with no XY barriers.
     * @par 輸入與捕獲 / Input and captures
     * 未命名參數由回呼協定傳入，本實作不使用；捕獲值提供目前函數作用域的設定與狀態。 / unnamed callback arguments are unused; captures provide settings and state from the enclosing scope.
     * @return 固定 false。 / Always false.
     * @endcond
     */
    [](double,double){return false;});require(far.wallSeamPoints==0,"no unrelated global hole filling");
    auto isolated=base;std::vector<Point> speck{measured.front()};completeWallSeams(speck,roi,walls,isolated,
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 測試用無屏障回呼，允許所有 XY。 / Test callback with no XY barriers.
     * @par 輸入與捕獲 / Input and captures
     * 未命名參數由回呼協定傳入，本實作不使用；捕獲值提供目前函數作用域的設定與狀態。 / unnamed callback arguments are unused; captures provide settings and state from the enclosing scope.
     * @return 固定 false。 / Always false.
     * @endcond
     */
    [](double,double){return false;});require(isolated.wallSeamPoints==0,"isolated measurement cannot anchor a bridge");
    std::cout<<"Wall-side measured/model seam: "<<result.wallSeamPoints<<" points\n";
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
