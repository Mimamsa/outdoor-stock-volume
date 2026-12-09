/** @file object_completion_test.cpp
 * @brief 獨立背景插值、機械不作支點及硬限制回歸。 / Independent background interpolation, machine exclusion and hard-limit regression.
 */
#include "object_completion.h"
#include "objects.h"
#include "roi.h"
#include "volume.h"
#include "walls.h"
#include <cmath>
#include <iostream>
#include <stdexcept>

/** @brief 驗證條件。 / Assert a condition.
 * @param[in] ok 必須成立的條件。 / Required condition.
 * @param[in] message 失敗訊息。 / Failure message.
 * @par 輸出 / Output
 * 失敗拋出例外；成功無回傳值。 / Throws on failure; otherwise no return value.
 */
static void require(bool ok,const char* message){if(!ok)throw std::runtime_error(message);}
/** @brief 已知背景斜面。 / Known background slope.
 * @param[in] x X（m）。 / X (m).
 * @param[in] y Y（m）。 / Y (m).
 * @return 高度（m）。 / Height (m).
 */
static double height(double x,double y){return 2+.2*x-.1*y;}
/** @brief 建立含已確認物件足跡的合成 ROI。 / Build a synthetic ROI with a verified object footprint.
 * @return 測試 ROI，車體量測仍被排除。 / Test ROI retaining machine exclusions.
 */
static RoiResult roiFor(){RoiResult r;r.valid=true;r.x0=r.y0=-5;r.cellSize=.5;r.width=r.height=20;r.mask.assign(400,1);r.low={-5,-5,0};r.high={5,5,10};
    r.objects=std::make_shared<ObjectReport>();r.objects->candidates.emplace_back();
    for(int x=-4;x<4;++x)for(int y=-4;y<4;++y)r.objects->excluded.insert({x,y});return r;}
/** @brief 建立背景及錯誤高位機械量測。 / Build background observations and elevated machine returns.
 * @param[in] ground 使用地面而非料面。 / Use ground instead of material.
 * @return 合成來源點。 / Synthetic observations.
 */
static std::vector<Point> scene(bool ground=false){std::vector<Point> p;auto r=roiFor();
    for(int x=-50;x<50;++x)for(int y=-50;y<50;++y){double px=(x+.5)*.1,py=(y+.5)*.1;bool object=r.objects->blocksXY(px,py);p.push_back({float(px),float(py),float(object?9:ground?0:height(px,py)),object?9.f:3.f});}return p;}
/** @brief 執行物件遮擋背景重建回歸。 / Run object-occlusion reconstruction regressions.
 * @return 通過 0、失敗 1。 / Zero on success, one on failure.
 */
int main(){try {
    auto roi=roiFor();auto points=scene(),original=points;CompletionResult result;result.peakHigh=10;
    completeObjectOcclusions(points,roi,nullptr,result);
    require(result.objectOcclusionPoints==400&&result.objectGroundPoints==0,"reconstruct the entire vehicle shadow from an independently supported material slope");
    for(const auto& p:result.model){require(roi.objects->blocksXY(p.x,p.y)&&!roi.contains(p),"estimates may cover a verified shadow while original machine membership remains excluded");require(std::abs(p.z-height(p.x,p.y))<1e-4&&std::isnan(p.intensity),"follow the exterior material surface, never machine roof heights");}
    require(result.model.size()==result.modelHeightRange.size(),"keep one sensitivity range per new model point");
    auto changed=points;for(auto& p:changed)if(p.intensity==9)p.z=50;
    CompletionResult independent;independent.peakHigh=10;completeObjectOcclusions(changed,roi,nullptr,independent);
    require(independent.model.size()==result.model.size(),"changing machine height cannot affect independent background support");
    for(size_t i=0;i<result.model.size();++i)require(independent.model[i].z==result.model[i].z,"machine observations never pull the replacement surface upward");
    for(size_t i=0;i<points.size();++i)require(points[i].x==original[i].x&&points[i].y==original[i].y&&points[i].z==original[i].z&&points[i].intensity==original[i].intensity,"source coordinates and intensity remain unchanged");
    CompletionResult floor;floor.peakHigh=10;completeObjectOcclusions(scene(true),roi,nullptr,floor);
    require(floor.objectGroundPoints==400&&calculateGridVolume({}, {},floor.model).volume==0,"ground-supported parking areas are filled at Z=0 without invented pile volume");
    auto mixed=points;mixed.push_back({.05f,.05f,0,4});CompletionResult protectedFloor;protectedFloor.peakHigh=10;completeObjectOcclusions(mixed,roi,nullptr,protectedFloor);
    for(const auto& p:protectedFloor.model)require(!(p.x>=0&&p.x<.1&&p.y>=0&&p.y<.1),"observed ground cannot be buried under positive material estimates");
    std::vector<Point> hidden,oneSide;
    for(const auto& p:points){if(p.intensity==9)hidden.push_back(p);if(p.intensity==9||p.x<-2)oneSide.push_back(p);}
    CompletionResult unsupported;unsupported.peakHigh=10;completeObjectOcclusions(hidden,roi,nullptr,unsupported);
    require(unsupported.model.empty()&&unsupported.objectOcclusionRejected>0,"machine points alone cannot seed their own compensation");
    unsupported={};unsupported.peakHigh=10;completeObjectOcclusions(oneSide,roi,nullptr,unsupported);
    require(unsupported.model.empty(),"one-sided observations cannot extrapolate across a vehicle shadow");
    auto forbidden=roi;forbidden.neighborExclusion.assign(400,0);for(int y=0;y<20;++y)for(int x=10;x<20;++x)forbidden.neighborExclusion[size_t(y)*20+size_t(x)]=1;
    CompletionResult separated;separated.peakHigh=10;completeObjectOcclusions(points,forbidden,nullptr,separated);
    for(const auto& p:separated.model)require(!forbidden.excludesNeighbor(p.x,p.y),"never compensate into excluded neighboring material");
    WallReport wall;wall.strips.push_back({{1,0,0,0},-5,5,0,10,false});
    for(int x=-3;x<=3;++x)for(int y=-3;y<=3;++y)wall.spatialIndex[{x,y}]={0};
    CompletionResult bounded;bounded.peakHigh=10;completeObjectOcclusions(points,roi,&wall,bounded);
    for(const auto& p:bounded.model)require(!wall.blocksXY(p.x,p.y,.1)&&!wall.isWallPoint(p),"object completion retains finite-wall barriers");
    auto elevated=wall;elevated.strips.front().z0=5;
    CompletionResult below;below.peakHigh=10;completeObjectOcclusions(points,roi,&elevated,below);
    require(below.objectOcclusionPoints<400,"an unscanned wall base is not evidence of an underpass");
    for(const auto& p:below.model)require(!elevated.blocksSurface(roi.supportX,roi.supportY,p,elevated.tolerance+.071),"retain wall-line clearance below the observed wall height");
    std::cout<<"Independent machine shadows, ground, immutable sources and barriers passed\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
