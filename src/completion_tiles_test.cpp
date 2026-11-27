/** @file completion_tiles_test.cpp
 * @brief 細補償分塊、邊界與凍結支點回歸測試。 / Fine-completion tiling, boundaries and frozen-anchor regressions.
 */
#include "completion_tiles.h"
#include "small_gaps.h"
#include "large_gaps.h"
#include "roi.h"
#include <cmath>
#include <iostream>
#include <map>
#include <stdexcept>

/** @brief 驗證合成條件。 / Assert a synthetic condition.
 * @param[in] ok 須成立的條件。 / Required condition.
 * @param[in] message 失敗訊息。 / Failure message.
 * @par 輸出 / Output
 * 無回傳值；失敗拋出 runtime_error。 / No return value; throw runtime_error on failure.
 */
static void require(bool ok,const char* message){if(!ok)throw std::runtime_error(message);}
/** @brief 已知測試平面。 / Known test plane.
 * @param[in] x X（m）。 / X (m).
 * @param[in] y Y（m）。 / Y (m).
 * @return 高度（m）。 / Height (m).
 */
static double surface(double x,double y){return 3+.2*x+.1*y;}
/** @brief 執行分塊補償驗證。 / Run tiled-completion checks.
 * @par 輸入 / Input
 * 使用合成平面及缺孔。 / Synthetic plane and holes.
 * @return 0 成功；1 失敗。 / Zero on success, one on failure.
 */
int main(){try {
    RoiResult wide;wide.valid=true;wide.x0=wide.y0=-100;wide.width=wide.height=400;wide.mask.assign(160000,1);
    wide.low={-100,-100,0};wide.high={100,100,5};auto narrow=wide;narrow.low={-4,-4,0};narrow.high={4,4,5};
    for(bool large:{false,true}) {
        std::vector<Point> measured;
        double hole=large?1.2:.3;
        for(int x=-35;x<35;++x)for(int y=-35;y<35;++y){double px=x*.1+.05,py=y*.1+.05;if(std::hypot(px,py)>=hole)measured.push_back({float(px),float(py),float(surface(px,py)),7});}
        auto unchanged=measured;
        CompletionResult reference;reference.low=narrow.low;reference.high=narrow.high;
        CompletionResult tiled;tiled.low=wide.low;tiled.high=wide.high;
        /** @cond LOCAL_CALLBACKS
         * @brief 執行指定合成平面補洞。 / Run the selected synthetic planar gap solver.
         * @param[in] p 量測點。 / Observations.
         * @param[in] r ROI。 / ROI.
         * @param[in,out] out 附加補點。 / Appended estimates.
         * @par 輸出 / Output
         * 無回傳值，更新 out。 / No return value; updates out.
         * @endcond
         */
        auto solve=[&](const std::vector<Point>& p,const RoiResult& r,CompletionResult& out){
            if(large)completeLargeGaps(p,r,out,20,/** @cond LOCAL_CALLBACKS
                 * @brief 無屏障測試回呼。 / Barrier-free test callback.
                 * @par 輸入 / Input
                 * 兩個未使用的 XY 座標（m）。 / Two unused XY coordinates (m).
                 * @return 固定 false，表示不阻擋。 / Always false, no barrier.
                 * @endcond
                 */
                [](double,double){return false;},
                /** @cond LOCAL_CALLBACKS
                 * @brief 已知平面的先驗與上下界。 / Known planar prior and bounds.
                 * @param[in] x X（m）。 / X (m).
                 * @param[in] y Y（m）。 / Y (m).
                 * @return 相同的基準、下界、上界高度。 / Equal baseline, lower and upper heights.
                 * @endcond
                 */
                [](double x,double y){double z=surface(x,y);return std::array<double,3>{z,z,z};},/** @cond LOCAL_CALLBACKS
                 * @brief 接受測試模型候選。 / Accept a test model candidate.
                 * @par 輸入 / Input
                 * 未使用的候選 Point。 / Unused candidate Point.
                 * @return 固定 true。 / Always true.
                 * @endcond
                 */
                [](const Point&){return true;});
            else completeSmallGaps(p,r,out,/** @cond LOCAL_CALLBACKS
                 * @brief 無屏障測試回呼。 / Barrier-free test callback.
                 * @par 輸入 / Input
                 * 兩個未使用的 XY 座標（m）。 / Two unused XY coordinates (m).
                 * @return 固定 false，表示不阻擋。 / Always false, no barrier.
                 * @endcond
                 */
                [](double,double){return false;},/** @cond LOCAL_CALLBACKS
                 * @brief 接受測試局部候選。 / Accept a test local candidate.
                 * @par 輸入 / Input
                 * 未使用的 Point 與模型主導標記。 / Unused Point and model-dominance flag.
                 * @return 固定 true。 / Always true.
                 * @endcond
                 */
                [](const Point&,bool){return true;});
        };
        solve(measured,narrow,reference);
        runFineCompletion(measured,wide,tiled,large?20:2,large?FineCompletionStage::Large:FineCompletionStage::Small,solve);
        require(!reference.local.empty()||!reference.model.empty(),"reference fills a supported synthetic hole");
        require(tiled.fineTiles>0,"large bounding rectangle executes bounded tiles");
        require(tiled.smallGapError.isEmpty()&&tiled.largeGapError.isEmpty(),"tile allocation respects each solver's resource limit");
        std::map<std::pair<int,int>,double> expected,actual;
        for(const auto* group:{&reference.local,&reference.model})for(const auto& p:*group)expected[{int(std::floor(p.x*10)),int(std::floor(p.y*10))}]=p.z;
        size_t total=0;
        for(const auto* group:{&tiled.local,&tiled.model})for(const auto& p:*group){
            ++total;actual[{int(std::floor(p.x*10)),int(std::floor(p.y*10))}]=p.z;
            require(std::abs(p.z-surface(p.x,p.y))<1e-4,"tile seams preserve the known plane height");
            require(std::isnan(p.intensity),"tiled estimates retain unknown intensity");
        }
        require(total==actual.size(),"half-open tile cores never duplicate an XY cell");
        require(actual.size()==expected.size(),"tiled core coverage matches the frozen single-pass reference");
        for(const auto& e:expected){auto it=actual.find(e.first);require(it!=actual.end()&&std::abs(it->second-e.second)<1e-4,"cross-core reconstruction agrees with the reference");}
        require(tiled.model.size()==tiled.modelHeightRange.size(),"model sensitivity ranges keep one entry per estimated point");
        require(measured.size()==unchanged.size()&&measured.front().x==unchanged.front().x&&measured.front().intensity==7,"measured XYZ and intensity stay unchanged");
        if(large)require(tiled.largeGapPoints==actual.size(),"large-gap counters count committed core points only");
        else require(tiled.smallGapLocalPoints+tiled.smallGapModelPoints==actual.size(),"small-gap counters count committed core points only");
    }
    std::cout<<"Bounded tiles match planar single-pass coverage without duplicate or propagated anchors\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
