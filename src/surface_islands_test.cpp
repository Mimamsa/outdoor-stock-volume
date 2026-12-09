/** @file surface_islands_test.cpp
 * @brief 封閉補償洞內的量測恢復與排除回歸。 / Measured-island recovery and exclusion regression checks.
 */
#include "roi.h"
#include "completion.h"
#include "walls.h"
#include "objects.h"
#include <cmath>
#include <iostream>
#include <stdexcept>
/** @brief 檢查回歸條件。 / Check a regression condition.
 * @param[in] ok 必須成立的條件。 / Required condition.
 * @param[in] message 失敗說明。 / Failure description.
 * @par 輸出與副作用 / Output and effects
 * 無回傳值；失敗時拋出例外。 / No return value; throws on failure.
 */
static void require(bool ok,const char* message){if(!ok)throw std::runtime_error(message);}
/** @brief 執行封閉小料面量測恢復測試。 / Run measured-fragment recovery checks.
 * @par 輸入 / Input
 * 無顯式參數，使用合成料面。 / No explicit inputs; uses synthetic surfaces.
 * @return 全部通過為 0，失敗為 1。 / Zero on success, one on failure.
 */
int main(){try {
    RoiResult roi;roi.valid=true;roi.cellSize=.25;roi.x0=roi.y0=-3;roi.width=roi.height=24;roi.mask.assign(576,1);roi.low={-2,-2,2};roi.high={2,2,4};
    for(size_t y=0;y<24;++y)for(size_t x=0;x<24;++x)if(std::abs(-3+(x+.5)*.25)<.7&&std::abs(-3+(y+.5)*.25)<.7)roi.mask[y*24+x]=0;
    std::vector<Point> source;
    CompletionResult fill;fill.valid=true;fill.low=roi.low;fill.high=roi.high;
    for(int y=-20;y<20;++y)for(int x=-20;x<20;++x){double px=x*.1+.04,py=y*.1+.04;Point p{float(px),float(py),float(3+.2*px-.1*py),19};source.push_back(p);if(roi.contains(p))fill.model.push_back(p);}
    auto original=source;auto recovered=roi;size_t count=recoverMeasuredSurfaceIslands(source,recovered,fill,nullptr,.15);
    require(count>100&&recovered.contains(Point{.04f,.04f,3.004f,19}),"restore genuine tiny measured surface removed by ROI inside a completed surface");
    require(recoverMeasuredSurfaceIslands(source,recovered,fill,nullptr,.15)==0,"recovery is idempotent and does not grow from restored points");
    require(!recovered.contains(Point{.04f,.04f,6.004f}),"restoration is exact-point membership, not a vertical column");
    for(size_t i=0;i<source.size();++i)require(source[i].x==original[i].x&&source[i].y==original[i].y&&source[i].z==original[i].z&&source[i].intensity==19,"preserve all measured XYZ and intensity");
    auto mixed=source;for(size_t i=0;i<mixed.size();++i)if(i%10==0&&!roi.contains(mixed[i]))mixed[i].z+=3;
    auto mixedRoi=roi;require(recoverMeasuredSurfaceIslands(mixed,mixedRoi,fill,nullptr,.15)>80,"minority high outliers do not erase a coherent measured island");
    for(const auto& p:mixedRoi.islandPoints)require(p[2]<4,"robust recovery does not restore the high outliers");
    auto wrong=source;for(auto& p:wrong)if(!roi.contains(p))p.z+=3;
    auto wrongRoi=roi;require(!recoverMeasuredSurfaceIslands(wrong,wrongRoi,fill,nullptr,.15),"reject a detached horizontal noise sheet inconsistent with surrounding material");
    auto ground=source;for(auto& p:ground)if(!roi.contains(p))p.z=0;
    auto groundRoi=roi;require(!recoverMeasuredSurfaceIslands(ground,groundRoi,fill,nullptr,.15),"observed ground cannot be restored as elevated pile");
    auto partialGround=source;for(auto& p:partialGround)if(!roi.contains(p)&&p.x<0)p.z=0;
    auto partialGroundRoi=roi;require(recoverMeasuredSurfaceIslands(partialGround,partialGroundRoi,fill,nullptr,.15)>30,"ground inside a hole protects its own cells without erasing nearby real material");
    for(const auto& p:partialGroundRoi.islandPoints)require(p[2]>.25,"preserve the exposed ground gap");
    auto neighbor=roi;neighbor.neighborExclusion.assign(576,0);for(size_t i=0;i<576;++i)neighbor.neighborExclusion[i]=!roi.mask[i];
    require(!recoverMeasuredSurfaceIslands(source,neighbor,fill,nullptr,.15),"neighbor exclusions cannot be restored");
    auto vehicle=roi;vehicle.objects=std::make_shared<ObjectReport>();
    for(long long x=-4;x<4;++x)for(long long y=-4;y<4;++y)vehicle.objects->excluded.insert({x,y});
    require(!recoverMeasuredSurfaceIslands(source,vehicle,fill,nullptr,.15),"vehicle footprints cannot be restored as measured pile");
    auto open=roi;for(size_t y=0;y<24;++y)for(size_t x=0;x<24;++x)if(std::abs(-3+(x+.5)*.25)<.7)open.mask[y*24+x]=0;
    auto openFill=fill;openFill.model.clear();for(const auto& p:source)if(open.contains(p))openFill.model.push_back(p);
    require(!recoverMeasuredSurfaceIslands(source,open,openFill,nullptr,.15),"an open outside boundary is not an enclosed hole");
    WallReport wall;wall.strips.push_back({{1,0,0,0},-1,1,0,5,false});auto wallRoi=roi;
    recoverMeasuredSurfaceIslands(source,wallRoi,fill,&wall,.15);
    for(const auto& xyz:wallRoi.islandPoints)require(!wall.blocksSurface(roi.supportX,roi.supportY,{xyz[0],xyz[1],xyz[2]}),"restored points respect finite wall barriers");
    require(fill.model.size()>100&&fill.model.front().intensity==19,"completion inputs remain unchanged");
    std::cout<<"Measured surface islands restored: "<<count<<"; exclusion and unchanged-source checks passed\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
