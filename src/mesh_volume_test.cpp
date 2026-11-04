/**
 * @file mesh_volume_test.cpp
 * @brief 合成回歸測試：XY Delaunay 三角網格體積積分。 / XY Delaunay triangle-mesh volume integration. Test fixtures and assertions.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#include "volume.h"
#include <cmath>
#include <iostream>
#include <stdexcept>
/**
 * @brief 驗證測試條件，失敗時以訊息拋出例外。 / Assert a test condition and throw with its message on failure.
 * @param[in] ok 斷言必須成立的條件。 / Condition that must hold.
 * @param[in] text 斷言失敗時的訊息。 / Message used on assertion failure.
 * @par 輸出與副作用 / Output and effects
 * 條件不成立時拋出 std::runtime_error；成功時無回傳值。 / Throws std::runtime_error on failure; otherwise no return value.
 */
static void require(bool ok,const char* text){if(!ok)throw std::runtime_error(text);}
/**
 * @brief 以絕對誤差比較測試數值。 / Compare test values using absolute error.
 * @param[in] a 比較的第一數值。 / First value.
 * @param[in] b 比較的第二數值。 / Second value.
 * @return true 表示差異在指定容許範圍內。 / True when the difference is within tolerance.
 */
static bool near(double a,double b){return std::abs(a-b)<1e-6;}
/**
 * @brief 執行 mesh_volume 模組的合成回歸測試，失敗時印出原因。 / Run synthetic regression checks for mesh_volume, printing the failure reason.
 * @par 輸入 / Input
 * 無顯式參數；成員函數讀取目前物件狀態。 / No explicit parameters; methods use current object state.
 * @return 0 表示全部斷言通過；1 表示捕捉到測試失敗。 / Zero if all assertions pass; one for a caught test failure.
 */
int main(){try {
    std::vector<Point> box,slope;
    for(int x=0;x<=10;++x)for(int y=0;y<=10;++y){float px=x*.1f,py=y*.1f;box.push_back({px,py,3});slope.push_back({px,py,2+.3f*px+.2f*py});}
    auto flat=calculateMeshVolume(box),tilted=calculateMeshVolume(slope);
    require(flat.valid&&near(flat.coveredArea,1)&&near(flat.volume,3),"analytic mesh prism with actual XY area");
    require(tilted.valid&&near(tilted.volume,2.25),"analytic sloping triangular surface integral");
    auto single=calculateMeshVolume({{0,0,1},{.1f,0,2},{0,.1f,3}});
    require(single.valid&&single.triangles==1&&near(single.volume,.01),"single triangular prism integrates mean vertex height");
    std::vector<Point> patch{{0,0,2},{.1f,0,2},{0,.1f,2},{.1f,.1f,2},{2,0,2},{2.1f,0,2},{2,.1f,2},{2.1f,.1f,2}};
    auto separated=calculateMeshVolume(patch);
    require(separated.valid&&near(separated.volume,.04)&&near(separated.coveredArea,.02)&&separated.rejectedTriangles>0,"do not bridge detached surfaces across large empty gaps");
    auto twice=box;twice.insert(twice.end(),box.begin(),box.end());auto dup=calculateMeshVolume(twice);
    require(near(dup.volume,flat.volume)&&dup.vertices==box.size(),"same XY duplicates do not multiply area");
    auto completion=calculateMeshVolume({{0,0,2}},{{.1f,0,2}},{{0,.1f,2}});
    require(completion.valid&&near(completion.volume,.01),"full measured and both completion groups participate");
    require(!calculateMeshVolume({{0,0,1},{1,0,1},{2,0,1}}).valid,"collinear input rejected safely");
    require(!calculateMeshVolume({}).valid&&!calculateMeshVolume(box,{}, {},0).valid,"empty and invalid settings rejected");
    auto negative=calculateMeshVolume({{0,0,-1},{.1f,0,-1},{0,.1f,-1},{NAN,0,4}});
    require(negative.valid&&negative.volume==0&&negative.invalidPoints==1,"below-ground vertices clamp to zero and invalid geometry is skipped");
    std::cout<<"Triangle mesh integration: analytic solids, slope, holes, duplicates and completion passed\n";
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
