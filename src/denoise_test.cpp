/**
 * @file denoise_test.cpp
 * @brief 合成回歸測試：體素連通群與局部表面去雜點。 / Voxel-component and local-surface denoising. Test fixtures and assertions.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#include "cloud.h"
#include "roi.h"
#include "walls.h"
#include "completion.h"
#include <QTemporaryDir>
#include <fstream>
#include <cmath>
#include <iostream>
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
 * @brief 向容器加入規則的合成斜面點。 / Append regularly sampled synthetic slope points.
 * @param[in,out] p 新增斜面點的容器。 / Container receiving slope points.
 * @param[in] offset 斜面 X 平移量（m）。 / Surface X offset (m).
 * @par 輸出與副作用 / Output and effects
 * 無回傳值；輸出為上述原地資料更新或物件／繪圖狀態變更。 / No return value; output is the in-place data or object/rendering state update described above.
 */
static void surface(std::vector<Point>& p,float offset){for(int x=0;x<12;++x)for(int y=0;y<12;++y)p.push_back({offset+x*.1f+.03f,y*.1f+.03f,.01f,7});}
/**
 * @brief 執行 denoise 模組的合成回歸測試，失敗時印出原因。 / Run synthetic regression checks for denoise, printing the failure reason.
 * @par 輸入 / Input
 * 無顯式參數；成員函數讀取目前物件狀態。 / No explicit parameters; methods use current object state.
 * @return 0 表示全部斷言通過；1 表示捕捉到測試失敗。 / Zero if all assertions pass; one for a caught test failure.
 */
int main(){try {
    std::vector<Point> raw;surface(raw,-3);surface(raw,3);
    // A dense repeated outlier group defeats a raw neighbor count.
    for(int i=0;i<500;++i)raw.push_back({0.01f,0.01f,3,9});
    auto radius=raw;removeRadiusOutliers(radius);size_t duplicateNoise=0;for(const auto& p:radius)duplicateNoise+=p.intensity==9;
    require(duplicateNoise==500,"raw density alone cannot reject a dense isolated group");
    auto p=voxelDownsample(radius);auto before=p;auto r=removeSmallDisconnectedComponents(p);
    require(r.applied&&r.removedCount==1&&r.removedComponents==1&&p.size()+1==before.size()&&p.size()>200,"remove dense raw group by its voxel-scale support, retain two real surfaces");
    for(const auto& q:p)require(q.intensity==7,"keep source intensity and do not invent new points");
    std::vector<Point> smallCluster;surface(smallCluster,0);for(int x=0;x<3;++x)for(int y=0;y<2;++y)smallCluster.push_back({5+x*.06f,y*.06f,1,8});
    auto cluster=voxelDownsample(smallCluster);auto cr=removeSmallDisconnectedComponents(cluster);require(cr.removedCount>0&&cr.removedComponents==1,"remove a multi-voxel floating component");
    std::vector<Point> connected;surface(connected,0);
    for(int z=1;z<=4;++z)connected.push_back({.55f,.55f,z*.15f,9});
    auto componentOnly=connected;DenoiseOptions noSurface;noSurface.surfaceFilter=false;
    auto without=removeSmallDisconnectedComponents(componentOnly,noSurface);
    require(without.removedCount==0,"a sparse spike connected to the ground defeats component filtering");
    auto connectedReport=removeSmallDisconnectedComponents(connected);
    require(connectedReport.surfaceRemovedCount==4&&connectedReport.removedComponents==0&&connectedReport.removedCount==4&&connected.size()==144,"reject connected elevated noise using frozen robust surface support");
    for(const auto& q:connected)require(q.intensity==7&&q.z==.01f,"surface cleanup preserves measured floor exactly");
    std::vector<Point> curved;
    for(int x=-15;x<=15;++x)for(int y=-15;y<=15;++y){float px=x*.1f,py=y*.1f;curved.push_back({px,py,1.5f-.7f*std::hypot(px,py),4});}
    auto curvedBefore=curved;auto curvedReport=removeSmallDisconnectedComponents(curved);
    require(curvedReport.removedCount==0&&curved.size()==curvedBefore.size(),"preserve a real curved conical pile including its apex and toes");
    std::vector<Point> vertical;
    for(int x=0;x<12;++x)for(int z=0;z<12;++z)vertical.push_back({x*.1f,0,z*.1f,5});
    require(removeSmallDisconnectedComponents(vertical).removedCount==0,"line-like XY support cannot authorize a height-field rejection");
    std::vector<Point> linear;surface(linear,0);for(int x=0;x<40;++x)linear.push_back({4+x*.15f,0,0,8});auto lr=removeSmallDisconnectedComponents(linear);require(lr.removedCount==0,"preserve extended sparse structure even below count threshold");
    std::vector<Point> tiny{{0,0,0,1},{.1f,0,0,2},{2,2,2,3}};auto tr=removeSmallDisconnectedComponents(tiny);require(!tr.applied&&tiny.size()==3&&!tr.message.isEmpty(),"no large reference surface means no destructive tiny-scene cleanup");
    DenoiseOptions disabled;disabled.enabled=false;auto unchanged=before;require(!removeSmallDisconnectedComponents(unchanged,disabled).attempted&&unchanged.size()==before.size(),"no-denoise disables second stage too");
    disabled.enabled=true;disabled.componentFilter=false;require(!removeSmallDisconnectedComponents(unchanged,disabled).attempted,"independent component toggle preserves old radius-only behavior");
    auto invalid=DenoiseOptions{};invalid.componentRadius=0;bool threw=false;try{removeSmallDisconnectedComponents(unchanged,invalid);}catch(const std::runtime_error&){threw=true;}require(threw,"reject invalid physical radius");
    auto repeat=before;auto rr=removeSmallDisconnectedComponents(repeat);require(rr.removedCount==r.removedCount&&repeat.size()==p.size(),"deterministic component decisions");for(size_t i=0;i<p.size();++i)require(p[i].x==repeat[i].x&&p[i].y==repeat[i].y&&p[i].z==repeat[i].z&&p[i].intensity==repeat[i].intensity,"preserve order and geometry");
    QTemporaryDir temporary;require(temporary.isValid(),"temporary PLY directory");
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 建立不同原始密度的暫存 PLY，供後續處理驗證。 / Create a temporary PLY at the requested raw density for later pipeline validation.
     * @param[in] name 暫存檔名，不是資料集特例。 / Temporary filename, not a dataset-specific branch.
     * @param[in] repeats 每個幾何點的重複數，用於控制原始密度。 / Repeats per geometric point controlling raw density.
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 寫出的暫存 PLY 路徑；檔案由 QTemporaryDir 管理。 / Written temporary PLY path; its lifetime is managed by QTemporaryDir.
     * @endcond
     */
    auto fixture=[&](const char* name,int repeats){std::vector<Point> source;std::vector<Point> geometry;surface(geometry,-3);surface(geometry,3);for(const auto& q:geometry)for(int k=0;k<repeats;++k)source.push_back(q);for(int k=0;k<5;++k)source.push_back({0,0,3,9});
        QString path=temporary.filePath(name);std::ofstream out(path.toStdString());out<<"ply\nformat ascii 1.0\nelement vertex "<<source.size()<<"\nproperty float x\nproperty float y\nproperty float z\nend_header\n";for(const auto& q:source)out<<q.x<<' '<<q.y<<' '<<q.z<<'\n';return path;};
    RoiOptions noRoi;noRoi.enabled=false;WallOptions noWall;noWall.enabled=false;CompletionOptions noFill;noFill.enabled=false;
    auto densePath=fixture("dense.ply",10),sparsePath=fixture("sparse.ply",1);
    auto dense=processCloud(densePath,0,{},false,&noRoi,&noWall,&noFill);
    require(dense.error.isEmpty()&&dense.componentDenoise.applied&&dense.componentDenoise.removedCount==1,"dense scans auto-enable voxel support cleanup");
    require(dense.componentDenoise.surfaceRemovedCount==0,"unaligned pipeline does not apply a height-field filter");
    auto sparse=processCloud(sparsePath,0,{},false,&noRoi,&noWall,&noFill);
    require(sparse.error.isEmpty()&&!sparse.componentDenoise.applied&&sparse.componentDenoise.removedCount==0,"sparse scans keep original radius behavior by default");
    DenoiseOptions forced;forced.denseComponentsOnly=false;
    auto force=processCloud(sparsePath,0,forced,false,&noRoi,&noWall,&noFill);
    require(force.error.isEmpty()&&force.componentDenoise.removedCount==1,"explicit force applies component cleanup to sparse scans");
    auto capped=processCloud(densePath,1,{},false,&noRoi,&noWall,&noFill);
    require(capped.componentDenoise.removedCount==dense.componentDenoise.removedCount&&capped.voxelFilteredCount==dense.voxelFilteredCount&&capped.after.size()==1,"voxel cleanup independent of preview cap");
    std::cout<<"Voxel component support removes dense isolated noise and preserves real surfaces\n";
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
