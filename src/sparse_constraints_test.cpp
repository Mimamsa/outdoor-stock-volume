/** @file sparse_constraints_test.cpp
 * @brief 稀疏斜面、占用格補密及硬屏障回歸。 / Sparse slopes, occupied-cell densification and barrier regression.
 */
#include "sparse_constraints.h"
#include <cmath>
#include <iostream>
#include <stdexcept>

/** @brief 驗證條件。 / Assert a condition.
 * @param[in] ok 須成立的條件。 / Required condition.
 * @param[in] message 失敗說明。 / Failure message.
 * @par 輸出 / Output
 * 失敗拋出例外；成功無回傳值。 / Throws on failure; otherwise no return value.
 */
static void require(bool ok,const char* message){if(!ok)throw std::runtime_error(message);}
/** @brief 已知非水平料面。 / Known nonhorizontal surface.
 * @param[in] x X（m）。 / X (m).
 * @param[in] y Y（m）。 / Y (m).
 * @return 高度（m）。 / Height (m).
 */
static double height(double x,double y){return 3+.3*x-.15*y;}
/** @brief 執行不依賴驗證檔的合成測試。 / Run synthetic tests without validation files.
 * @return 通過為 0，失敗為 1。 / Zero on success, one on failure.
 */
int main(){try {
    RoiResult roi;roi.valid=true;roi.x0=-4;roi.y0=-4;roi.cellSize=.5;roi.width=16;roi.height=16;roi.mask.assign(256,0);
    std::vector<Point> source;
    for(int x=-5;x<=5;++x)for(int y=-5;y<=5;++y){double px=x*.4+.07,py=y*.4+.09;source.push_back({float(px),float(py),float(height(px,py)),17});}
    source.push_back({.11f,.13f,9,23}); // 少數高雜點。 / Minority high outlier.
    source.push_back({3.1f,3.1f,4,29}); // 無局部片支撐。 / Unsupported isolated return.
    auto original=source;CompletionResult result;
    for(int x=-12;x<=12;++x)for(int y=-12;y<=12;++y){double px=x*.25+.125,py=y*.25+.125;
        result.model.push_back({float(px),float(py),float(height(px,py)+.3)});result.modelHeightRange.push_back({float(height(px,py)),float(height(px,py)+.6)});}
    source.push_back({.61f,.51f,0,31});
    /** @cond LOCAL_CALLBACKS
     * @brief 合成有限域，右側為硬屏障。 / Synthetic bounded domain with a right-side barrier.
     * @param[in] p 候選點（m）。 / Candidate (m).
     * @return 是否在允許域內。 / Whether inside the allowed domain.
     * @endcond */
    auto supported=[](const Point& p){return p.x<1.5&&std::abs(p.y)<3&&p.z>=.25;};
    /** @cond LOCAL_CALLBACKS
     * @brief 合成頂高檢查。 / Synthetic height cap.
     * @param[in] p 補點（m）。 / Estimate (m).
     * @return 是否低於頂高。 / Whether below the cap.
     * @endcond */
    auto accept=[](const Point& p){return p.z<5;};
    size_t initial=result.model.size();constrainSparseSurface(source,roi,result,.25,supported,accept);
    require(result.sparseMeasurements.size()>50,"coherent sparse face contributes exact original measurements outside the old ROI");
    require(result.sparseFillPoints>50,"densify sparse occupied coarse cells rather than leaving pixel-size holes");
    require(!roi.contains(source[121])&&!roi.contains(source[122]),"reject high outlier and isolated observation");
    for(const auto& p:result.sparseMeasurements){require(p.intensity==17&&std::abs(p.z-height(p.x,p.y))<1e-5,"preserve coherent observations and intensity");require(supported(p),"restored observations respect barriers");}
    for(size_t i=initial;i<result.model.size();++i){const auto& p=result.model[i];require(std::abs(p.z-height(p.x,p.y))<1e-4,"new estimates follow the measured slope instead of the biased model");require(supported(p)&&std::isnan(p.intensity),"new estimates respect domain and carry no invented intensity");require(!(p.x>=.6&&p.x<.7&&p.y>=.5&&p.y<.6),"ground cell is never filled");}
    require(result.model.size()==result.modelHeightRange.size(),"sensitivity ranges stay aligned");
    for(size_t i=0;i<original.size();++i)require(source[i].x==original[i].x&&source[i].y==original[i].y&&source[i].z==original[i].z&&source[i].intensity==original[i].intensity,"source measurements are unchanged");
    auto isolated=RoiResult(roi);isolated.islandPoints.clear();isolated.islandFootprint.clear();CompletionResult unsupported;
    constrainSparseSurface(source,isolated,unsupported,.25,supported,accept);
    require(unsupported.sparseMeasurements.empty()&&unsupported.model.empty(),"raw points alone cannot seed their own unsupported surface");
    auto holeRoi=roi;holeRoi.low={-2,-2,0};holeRoi.high={2,2,5};CompletionResult hole;
    for(int x=-20;x<20;++x)for(int y=-20;y<20;++y){if(x>=-4&&x<=4&&y>=-4&&y<=4)continue;
        double px=(x+.5)*.1,py=(y+.5)*.1;hole.model.push_back({float(px),float(py),float(height(px,py))});hole.modelHeightRange.push_back({float(height(px,py)-.2),float(height(px,py)+.2)});}
    /** @cond LOCAL_CALLBACKS
     * @brief 合成無額外屏障的接受函數。 / Synthetic acceptance without extra barriers.
     * @param[in] p 候選補點（m）。 / Candidate estimate (m).
     * @return 接受有限正高度。 / Accept finite positive heights.
     * @endcond */
    auto allow=[](const Point& p){return std::isfinite(p.z)&&p.z>.25;};
    auto originalHole=hole;size_t rim=hole.model.size();completeEnclosedSurfaceHoles({},holeRoi,hole,allow);
    require(hole.finalHolePatches==1&&hole.finalHolePoints==81,"fill the entire enclosed hole on the final frozen surface");
    for(size_t i=rim;i<hole.model.size();++i){const auto& p=hole.model[i];require(std::abs(p.z-height(p.x,p.y))<1e-4,"harmonic fill follows nonhorizontal measured boundary heights");}
    for(size_t i=0;i<rim;++i)require(hole.model[i].z==originalHole.model[i].z,"existing estimates stay unchanged");
    auto rough=originalHole;
    for(auto& p:rough.model)if(p.x>.5&&p.x<.6&&p.y>0&&p.y<.1)p.z+=.45f;
    completeEnclosedSurfaceHoles({},holeRoi,rough,allow);
    require(rough.finalHolePoints==81,"a locally rough boundary does not veto an otherwise smooth enclosed surface");
    auto guarded=originalHole;completeEnclosedSurfaceHoles({Point{.05f,.05f,0}},holeRoi,guarded,allow);
    require(guarded.finalHolePoints==0,"observed ground vetoes enclosed-hole fill");
    guarded=originalHole;completeEnclosedSurfaceHoles({Point{.05f,.05f,8}},holeRoi,guarded,allow);
    require(guarded.finalHolePoints==0,"inconsistent hidden observations cannot be painted over");
    guarded=originalHole;completeEnclosedSurfaceHoles({},holeRoi,guarded,supported);
    require(guarded.finalHolePoints==81,"valid hole remains repairable under domain checks");
    guarded=originalHole;
    /** @cond LOCAL_CALLBACKS
     * @brief 模擬穿越孔洞的牆／排除區。 / Simulate a wall or exclusion crossing the hole.
     * @param[in] p 補點（m）。 / Estimate (m).
     * @return 只接受負 X。 / Accept negative X only.
     * @endcond */
    auto half=[](const Point& p){return p.x<0;};
    completeEnclosedSurfaceHoles({},holeRoi,guarded,half);require(guarded.finalHolePoints==0,"reject holes crossing an exclusion instead of partially seeding later fills");
    CompletionResult open;
    for(size_t i=0;i<originalHole.model.size();++i){const auto& p=originalHole.model[i];if(p.x>0&&p.y>0&&p.y<.1)continue;open.model.push_back(p);open.modelHeightRange.push_back(originalHole.modelHeightRange[i]);}
    completeEnclosedSurfaceHoles({},holeRoi,open,allow);require(open.finalHolePoints==0,"open missing face is never closed by the final hole pass");
    std::cout<<"Sparse constraints: "<<result.sparseMeasurements.size()<<" measured / "<<result.sparseFillPoints<<" densified\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
