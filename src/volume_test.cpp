/**
 * @file volume_test.cpp
 * @brief 合成回歸測試：0.1 m XY 柵格平均高度積分與體積報告。 / Volume reports and mean-height integration on 0.1 m XY cells. Test fixtures and assertions.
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
 * @param[in] message 斷言失敗時的訊息。 / Message used on assertion failure.
 * @par 輸出與副作用 / Output and effects
 * 條件不成立時拋出 std::runtime_error；成功時無回傳值。 / Throws std::runtime_error on failure; otherwise no return value.
 */
static void require(bool ok,const char* message){if(!ok)throw std::runtime_error(message);}
/**
 * @brief 以絕對誤差比較測試數值。 / Compare test values using absolute error.
 * @param[in] a 比較的第一數值。 / First value.
 * @param[in] b 比較的第二數值。 / Second value.
 * @param[in] tolerance 絕對誤差容許值。 / Absolute error tolerance.
 * @return true 表示差異在指定容許範圍內。 / True when the difference is within tolerance.
 */
static bool near(double a,double b,double tolerance=1e-9){return std::abs(a-b)<tolerance;}
/**
 * @brief 執行 volume 模組的合成回歸測試，失敗時印出原因。 / Run synthetic regression checks for volume, printing the failure reason.
 * @par 輸入 / Input
 * 無顯式參數；成員函數讀取目前物件狀態。 / No explicit parameters; methods use current object state.
 * @return 0 表示全部斷言通過；1 表示捕捉到測試失敗。 / Zero if all assertions pass; one for a caught test failure.
 */
int main(){try {
    std::vector<Point> measured{{.02f,.02f,1},{.04f,.04f,3},{.12f,.02f,10},{-.02f,-.02f,2},{1.02f,1.02f,4}};
    std::vector<Point> local{{.06f,.06f,5}},model{{.08f,.08f,7},{.22f,.02f,6}};
    auto result=calculateGridVolume(measured,local,model);
    require(result.valid&&near(result.volume,.26)&&near(result.measuredVolume,.18),"mean all points once within each cell, then sum cell volumes");
    require(result.occupiedCells==5&&result.measuredCells==4&&result.estimateOnlyCells==1&&result.mixedCells==1,"negative XY floors correctly; holes omitted; shared cells counted once");
    require(near(result.coveredArea,.05)&&near(result.meanHeight,5.2),"area and average occupied-cell height agree with volume");
    require(result.measuredPoints==5&&result.estimatedPoints==3&&measured[0].z==1&&model[0].z==7,"preserve measurements and estimates");
    std::vector<Point> box,slope;
    for(int x=0;x<10;++x)for(int y=0;y<20;++y){float px=x*.1f+.05f,py=y*.1f+.05f;box.push_back({px,py,3});slope.push_back({px,py,float(3+.2*px+.1*py)});}
    auto constant=calculateGridVolume(box),tilted=calculateGridVolume(slope);
    require(constant.occupiedCells==200&&near(constant.volume,6)&&near(tilted.volume,6.4,1e-6),"analytic prism and tilted surface integrals");
    for(int k=0;k<500;++k)box.push_back(box.front());auto dense=calculateGridVolume(box);
    require(near(dense.volume,constant.volume),"point density never multiplies a cell's volume");
    require(!calculateGridVolume({}).valid,"empty input has no fabricated zero result");
    auto invalid=calculateGridVolume({{NAN,0,4},{0,INFINITY,4},{0,0,NAN},{1e14f,0,1}});
    require(!invalid.valid&&invalid.invalidPoints==4,"nonfinite and oversized coordinates excluded before integer conversion");
    auto below=calculateGridVolume({{.02f,.02f,-1},{.04f,.04f,3}});
    require(below.valid&&near(below.volume,.015)&&below.belowGroundPoints==1,"below-ground heights contribute zero above-ground material");
    std::cout<<"0.1 m mean-height integral: "<<result.volume<<" m3, analytic prism "<<constant.volume<<" m3\n";
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
