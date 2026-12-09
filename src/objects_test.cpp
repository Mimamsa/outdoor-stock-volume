/**
 * @file objects_test.cpp
 * @brief 合成回歸測試：依幾何證據排除分離的疑似剛性物件。 / Geometric exclusion of detached rigid-object candidates. Test fixtures and assertions.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#include "objects.h"
#include "roi.h"
#include <cmath>
#include <iostream>
#include <stdexcept>
/**
 * @brief 驗證測試條件，失敗時以訊息拋出例外。 / Assert a test condition and throw with its message on failure.
 * @param[in] condition 斷言必須成立的條件。 / Condition that must hold.
 * @param[in] message 斷言失敗時的訊息。 / Message used on assertion failure.
 * @par 輸出與副作用 / Output and effects
 * 條件不成立時拋出 std::runtime_error；成功時無回傳值。 / Throws std::runtime_error on failure; otherwise no return value.
 */
static void require(bool condition,const char* message){if(!condition)throw std::runtime_error(message);}
/**
 * @brief 建立具有可控制缺測或幾何變換的合成點雲。 / Build a synthetic cloud with controlled missing data or geometric transforms.
 * @param[in] angle XY 旋轉角（弧度）。 / XY rotation angle (radians).
 * @param[in] tx X 平移量（m）。 / X translation (m).
 * @param[in] ty Y 平移量（m）。 / Y translation (m).
 * @param[in] attach 是否將物件與料堆相連。 / Whether to connect the object to the pile.
 * @return 合成測試資料；不讀寫驗證點雲。 / Synthetic test data without reading or writing validation scans.
 */
static std::vector<Point> scene(double angle=0,double tx=0,double ty=0,bool attach=false) {
    std::vector<Point> p;
    for(int x=-65;x<=65;++x)for(int y=-55;y<=55;++y){double px=x*.2,py=y*.2,r=std::sqrt(px*px/144+py*py/100);if(r<1)p.push_back({float(px),float(py),float(9*(1-r)),1});}
    for(int x=0;x<=24;++x)for(int y=0;y<=60;++y)p.push_back({float(13.3+x*.1),float(-3+y*.1),3,2});
    for(int z=4;z<=30;++z)for(int y=0;y<=60;++y)for(double x:{13.3,15.7})p.push_back({float(x),float(-3+y*.1),float(z*.1),2});
    for(int z=4;z<=30;++z)for(int x=0;x<=24;++x)for(double y:{-3.,3.})p.push_back({float(13.3+x*.1),float(y),float(z*.1),2});
    // Small detached sloping material and a flat low pad must not become vehicles.
    for(int x=-12;x<=12;++x)for(int y=-12;y<=12;++y){double px=x*.15,py=y*.15,r=std::hypot(px,py);if(r<1.8)p.push_back({float(-15+px),float(py),float(2.5*(1-r/1.8)),3});}
    for(int x=0;x<20;++x)for(int y=0;y<20;++y)p.push_back({float(-4+x*.1),float(13+y*.1),.8f,4});
    for(int x=0;x<=110;++x)for(int y=0;y<=10;++y)p.push_back({float(-10+x*.1),float(18+y*.1),2.5f,5});
    for(int x=0;x<=110;++x)for(int z=5;z<=25;++z)for(double y:{18.,19.})p.push_back({float(-10+x*.1),float(y),float(z*.1),5});
    if(attach)for(int x=90;x<=135;++x)for(int y=-2;y<=2;++y)p.push_back({x*.1f,y*.1f,2,6});
    for(auto& point:p){double x=point.x,y=point.y;point.x=float(tx+std::cos(angle)*x-std::sin(angle)*y);point.y=float(ty+std::sin(angle)*x+std::cos(angle)*y);}
    return p;
}
/**
 * @brief 建立對應合成場景的測試 ROI。 / Construct the test ROI for the synthetic scene.
 * @param[in] p 合成場景點雲（m）。 / Synthetic scene points (m).
 * @return 合成測試資料；不讀寫驗證點雲。 / Synthetic test data without reading or writing validation scans.
 */
static RoiResult roiFor(const std::vector<Point>& p) {
    RoiResult roi;roi.cellSize=.5;roi.x0=roi.y0=-100;roi.width=roi.height=400;roi.mask.assign(160000,1);refreshRoiStatistics(p,roi,.15);return roi;
}
/**
 * @brief 執行 objects 模組的合成回歸測試，失敗時印出原因。 / Run synthetic regression checks for objects, printing the failure reason.
 * @par 輸入 / Input
 * 無顯式參數；成員函數讀取目前物件狀態。 / No explicit parameters; methods use current object state.
 * @return 0 表示全部斷言通過；1 表示捕捉到測試失敗。 / Zero if all assertions pass; one for a caught test failure.
 */
int main(){try {
    for(auto transform:{std::array<double,3>{0,0,0},std::array<double,3>{.63,25.37,-16.19}}) {
        auto points=scene(transform[0],transform[1],transform[2]),original=points;auto roi=roiFor(points);size_t before=roi.pointCount;
        excludeRigidObjects(points,roi);
        require(roi.valid&&roi.objects&&roi.objects->candidates.size()==1,"detect detached rigid object without a location prior, including rotated translated scene");
        size_t vehicle=0;
        for(const auto& p:points)if(p.z>=.15) {
            if(p.intensity==2){++vehicle;require(!roi.contains(p)&&roi.objects->blocksXY(p.x,p.y),"exclude vehicle roof and sides from point ROI and completion footprint");}
            else require(roi.contains(p),"preserve main pile, detached sloping material and low flat pad");
        }
        require(roi.objects->removedPoints==vehicle&&before-roi.pointCount==vehicle,"exclusion count is measured points rather than display cap or estimates");
        for(size_t i=0;i<points.size();++i)require(points[i].x==original[i].x&&points[i].y==original[i].y&&points[i].z==original[i].z&&points[i].intensity==original[i].intensity,"source coordinates and intensity unchanged");
        size_t after=roi.pointCount;excludeRigidObjects(points,roi);require(roi.pointCount==after,"repeat exclusion is idempotent");
    }
    auto attached=scene(0,0,0,true);for(auto& p:attached)if(p.intensity==6)p.z=3.2;
    for(int x=70;x<90;++x)for(int y=-2;y<=2;++y)attached.push_back({x*.1f,y*.1f,3.2f,6});
    auto attachedRoi=roiFor(attached);excludeRigidObjects(attached,attachedRoi);
    require(attachedRoi.objects&&attachedRoi.objects->candidates.empty(),"retain attached ambiguous structures rather than cut into dominant pile");
    auto lowBridge=scene(0,0,0,true);for(auto& p:lowBridge)if(p.intensity==6)p.z=.5;
    auto lowRoi=roiFor(lowBridge);excludeRigidObjects(lowBridge,lowRoi);
    require(lowRoi.objects&&lowRoi.objects->candidates.size()==1,"height layers detach a vehicle joined only by low ground-level measurements");
    for(const auto& p:lowBridge)if(p.intensity==2)require(!lowRoi.contains(p),"layered detection excludes vehicle after low bridge separation");
    for(double bridgeHeight:{1.5,2.3,2.6}) {
        auto connected=scene(0,0,0,true);
        // Taller body retains a roof above the highest bridge; protect the sloping pile below it.
        for(auto& p:connected){if(p.intensity==2)p.z*=1.5;if(p.intensity==6)p.z=float(bridgeHeight);}
        auto connectedRoi=roiFor(connected);excludeRigidObjects(connected,connectedRoi);
        require(connectedRoi.objects&&connectedRoi.objects->candidates.size()==1,"higher slices detach a verified lower body from elevated bridge measurements");
        for(const auto& p:connected){if(p.intensity==2)require(!connectedRoi.contains(p),"exclude the complete body below the separating slice");if(p.intensity==1||p.intensity==3)require(connectedRoi.contains(p),"higher slicing preserves material surfaces and small piles");}
    }
    auto tall=scene();
    for(int z=31;z<=120;++z)for(int x=0;x<3;++x)for(int y=0;y<5;++y)tall.push_back({14.2f+x*.1f,-.2f+y*.1f,z*.1f,8});
    auto tallRoi=roiFor(tall);excludeRigidObjects(tall,tallRoi);
    require(tallRoi.objects&&tallRoi.objects->candidates.size()==1&&tallRoi.objects->candidates.front().raisedArm,"verify body and narrow raised boom independently instead of rejecting total height");
    for(const auto& p:tall)if(p.intensity==2||p.intensity==8)require(!tallRoi.contains(p),"remove both the machine body and its high boom");
    auto turned=tall;
    for(auto& p:turned){double x=p.x,y=p.y;p.x=float(23.17+std::cos(.41)*x-std::sin(.41)*y);p.y=float(-13.29+std::sin(.41)*x+std::cos(.41)*y);}
    auto turnedRoi=roiFor(turned);excludeRigidObjects(turned,turnedRoi);
    require(turnedRoi.objects&&turnedRoi.objects->candidates.size()==1&&turnedRoi.objects->candidates.front().raisedArm,"raised-boom verification works after rotation and translation");
    auto broad=scene();
    for(int z=40;z<=120;++z)for(int x=0;x<=22;++x)for(int y=0;y<=56;++y)if(x==0||x==22||y==0||y==56)broad.push_back({13.4f+x*.1f,-2.8f+y*.1f,z*.1f,8});
    auto broadRoi=roiFor(broad);excludeRigidObjects(broad,broadRoi);
    require(broadRoi.objects&&broadRoi.objects->candidates.empty(),"a tall broad structure cannot pass by globally relaxing vehicle height");
    auto invalid=scene();auto invalidRoi=roiFor(invalid);size_t before=invalidRoi.pointCount;invalid.push_back({NAN,0,0});excludeRigidObjects(invalid,invalidRoi);
    require(invalidRoi.valid&&invalidRoi.pointCount==before&&invalidRoi.objects&&!invalidRoi.objects->error.isEmpty(),"invalid object input preserves existing ROI");
    std::cout<<"Rigid object geometry, pose changes, pile protection, ambiguity and exclusions passed\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
