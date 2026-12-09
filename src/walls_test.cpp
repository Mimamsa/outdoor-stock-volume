/**
 * @file walls_test.cpp
 * @brief 合成回歸測試：有限牆面偵測、查詢與接觸精修。 / Finite-wall detection, queries and contact refinement. Test fixtures and assertions.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#include "walls.h"
#include "roi.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
/**
 * @brief 驗證測試條件，失敗時以訊息拋出例外。 / Assert a test condition and throw with its message on failure.
 * @param[in] value 斷言必須成立的條件。 / Condition that must hold.
 * @param[in] message 斷言失敗時的訊息。 / Message used on assertion failure.
 * @par 輸出與副作用 / Output and effects
 * 條件不成立時拋出 std::runtime_error；成功時無回傳值。 / Throws std::runtime_error on failure; otherwise no return value.
 */
static void require(bool value,const char* message){if(!value)throw std::runtime_error(message);}
/**
 * @brief 執行 walls 模組的合成回歸測試，失敗時印出原因。 / Run synthetic regression checks for walls, printing the failure reason.
 * @par 輸入 / Input
 * 無顯式參數；成員函數讀取目前物件狀態。 / No explicit parameters; methods use current object state.
 * @return 0 表示全部斷言通過；1 表示捕捉到測試失敗。 / Zero if all assertions pass; one for a caught test failure.
 */
int main(){try {
    std::vector<Point> scene;
    for(int y=0;y<200;++y)for(int z=2;z<50;++z)scene.push_back({.05f,y*.1f,z*.1f,3});
    const size_t wallPoints=scene.size();
    // 斜坡靠近牆且局部遮擋，僅牆平面附近點可移除。
    // Nearby sloping material must survive; a coplanar distant object must not be extrapolated away.
    for(int x=4;x<60;++x)for(int y=40;y<65;++y)scene.push_back({x*.1f,y*.1f,float(5.-x*.06),7});
    scene.push_back({.05f,50,3,9});
    auto report=detectAndRemoveWalls(scene);
    require(report.wallCount>=1&&report.removedCount>wallPoints*.5,"detect supported vertical wall despite adjacent pile");
    require(std::count_if(scene.begin(),scene.end(),
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 以合成強度標記辨識測試幾何，不作實際物件分類。 / Identify test geometry by synthetic intensity tags.
     * @param[in] p 輸入點或點雲（m）。 / Input point or point cloud (m).
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 符合測試標記時為 true。 / True if the synthetic tag matches.
     * @endcond
     */
    [](const Point& p){return p.intensity==7;})==56*25,"preserve adjacent sloping pile");
    require(std::any_of(scene.begin(),scene.end(),
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 以合成強度標記辨識測試幾何，不作實際物件分類。 / Identify test geometry by synthetic intensity tags.
     * @param[in] p 輸入點或點雲（m）。 / Input point or point cloud (m).
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 符合測試標記時為 true。 / True if the synthetic tag matches.
     * @endcond
     */
    [](const Point& p){return p.intensity==9;}),"finite wall does not extrapolate to distant coplanar point");
    require(report.blocksXY(.05,10,.5)&&!report.blocksXY(5,10,.5),"wall footprint barrier bounded");
    require(!report.isWallPoint({.5f,2,3}),"preserve material outside plane tolerance");
    std::vector<Point> slope;
    for(int x=0;x<120;++x)for(int y=0;y<120;++y)slope.push_back({x*.1f,y*.1f,x*.3f});
    auto slopeReport=detectAndRemoveWalls(slope);
    require(slopeReport.removedCount==0&&slopeReport.wallCount==0,"steep but nonvertical pile slope is not wall");
    std::vector<Point> tilted;
    for(int y=0;y<200;++y)for(int z=2;z<50;++z) {
        float py=y*.1f,pz=z*.1f;tilted.push_back({float(.05+.1*py+.04*pz),py,pz,4});
    }
    auto tiltedReport=detectAndRemoveWalls(tilted);
    require(tiltedReport.wallCount>=1&&tiltedReport.removedCount>8000,"tilted wall at arbitrary XY orientation detected");
    Point tiltedContact{.74f,5.f,1.f};
    require(tiltedReport.blocksXY(tiltedContact.x,tiltedContact.y,0)&&!tiltedReport.blocksSurface(3,5,tiltedContact),"actual surface height avoids inflated tilted-wall projection");
    require(tiltedReport.blocksSurface(3,5,{.3f,5,1}),"height-aware wall barrier still rejects the opposite side");
    std::vector<Point> low;
    for(int y=0;y<200;++y)for(int z=2;z<14;++z)low.push_back({.05f,y*.1f,z*.1f});
    require(detectAndRemoveWalls(low).removedCount==0,"low vertical face below minimum height preserved");
    // 稀疏實牆需跨尺度整合，旁邊坡面仍保留。 / Integrate sparse walls without deleting adjacent slopes.
    std::vector<Point> sparseWall;
    for(int y=0;y<80;++y)for(int z=0;z<7;++z)sparseWall.push_back({.03f,float(y*.3+.07),float(2.3+z*.3),6});
    auto sparseWallReport=detectAndRemoveWalls(sparseWall);
    require(sparseWallReport.wallCount>0&&sparseWallReport.removedCount>400,"coarse patches recover a long sparse observed wall");
    std::vector<Point> terminalWall;
    for(int y=0;y<200;++y)if(y<120||y>=160)for(int z=2;z<50;++z)terminalWall.push_back({.05f,y*.1f,z*.1f,6});
    auto terminalReport=detectAndRemoveWalls(terminalWall);
    require(terminalReport.isWallPoint({.05f,18.f,3.f})&&!terminalReport.isWallPoint({.05f,14.f,3.f}),"short coplanar terminal is observed wall while the unmeasured gap is not deleted");
    std::vector<Point> sparse{{0,0,0},{0,0,5}};
    require(detectAndRemoveWalls(sparse).removedCount==0,"sparse pair not a wall");
    // 少點數殘牆及薄牆頂；靠牆斜坡與橫向延續的高位平面不可一起切掉。
    // Sparse wall fragments/caps must be removed without cutting slopes or broad high surfaces.
    std::vector<Point> residuals;
    for(int y=0;y<3;++y)for(int z=0;z<3;++z)residuals.push_back({.24f,float(2.13+y*.15),float(3.13+z*.2),41});
    for(int x=0;x<2;++x)for(int y=0;y<6;++y)residuals.push_back({float(.18+x*.08),float(5.13+y*.1),5.2f,42});
    for(int x=0;x<10;++x)for(int y=0;y<10;++y){double px=.2+x*.1,py=8.1+y*.1;residuals.push_back({float(px),float(py),float(3-.5*px),43});}
    for(int x=0;x<10;++x)for(int y=0;y<10;++y)residuals.push_back({float(.2+x*.1),float(12.1+y*.1),5.f,44});
    residuals.push_back({3,5,5.2f,45});residuals.push_back({.24f,50,3.2f,46});
    for(int y=0;y<3;++y)for(int z=0;z<3;++z)residuals.push_back({.85f,float(17.13+y*.15),float(4.8+z*.2),47});
    auto residualOriginal=residuals;auto refined=report;auto runsBefore=refined.runs;
    refineWallResiduals(residuals,refined);
    size_t tags[8]{};for(const auto& p:residuals)++tags[int(p.intensity)-40];
    require(tags[1]==0&&tags[2]==0&&tags[7]==0,"remove sparse vertical residuals and a measured thin wall cap");
    require(tags[3]==100&&tags[4]==100&&tags[5]==1&&tags[6]==1,"preserve adjacent material, a broad high surface and distant observations");
    require(refined.residualRemovedCount==30&&refined.capFragments>0,"report residual removals separately");
    require(refined.runs.size()==runsBefore.size(),"post-link refinement cannot add or remove endpoint runs");
    for(size_t i=0;i<runsBefore.size();++i)require(refined.runs[i].line==runsBefore[i].line,"preserve endpoint coordinates");
    for(const auto& p:residuals){bool exact=false;for(const auto& q:residualOriginal)exact|=p.x==q.x&&p.y==q.y&&p.z==q.z&&p.intensity==q.intensity;require(exact,"survivors preserve XYZ and intensity");}
    WallReport inferredOnly;inferredOnly.strips.push_back({{1,0,0,-.05},-20,0,0,6,true});
    auto inferredPoints=residualOriginal;refineWallResiduals(inferredPoints,inferredOnly);
    require(inferredPoints.size()==residualOriginal.size(),"an inferred wall alone cannot delete residual observations");
    std::vector<Point> roiScene;
    for(int x=-12;x<=12;++x)for(int y=0;y<24;++y)for(int j=0;j<4;++j)roiScene.push_back({float(x*.5+.1+j*.03),float(y*.5+.1),2,8});
    RoiOptions roiOptions;roiOptions.coreRadius=0;roiOptions.bridgeDistance=1;roiOptions.margin=1;roiOptions.minArea=1;
    auto roi=extractPileRoi(roiScene,roiOptions,&report);
    require(roi.valid&&!roi.contains(.05,10),"ROI closing, hole inclusion and margin cannot resurrect wall barrier");
    std::vector<Point> contactPile;
    for(int x=0;x<20;++x)for(int y=0;y<24;++y)for(int j=0;j<4;++j)
        contactPile.push_back({float(x*.5+.30+j*.03),float(y*.5+.1),2,8});
    // The .0-.5 m cell intersects the wall but its measured material is clear of it.
    auto contactRoi=extractPileRoi(contactPile,roiOptions,&report);
    require(contactRoi.valid&&contactRoi.contactCells>0&&contactRoi.contains(.3,5.1),"recover measured pile inside wall-intersecting raster cells");
    require(!contactRoi.contains(.05,5.1)&&!contactRoi.contains(-.2,5.1),"precise contact recovery excludes wall and opposite side");
    require(report.crossesXY(2,5,-2,5)&&!report.crossesXY(2,50,-2,50),"wall side constraint respects finite endpoints");
    auto contactOriginal=contactPile;
    contactPile.push_back({-.2f,5.1f,2,9});contactPile.push_back({-.25f,5.1f,2,9});contactPile.push_back({-.3f,5.1f,2,9});
    auto sidedRoi=extractPileRoi(contactPile,roiOptions,&report);
    require(sidedRoi.valid&&sidedRoi.contains(.3,5.1)&&!sidedRoi.contains(-.2,5.1),"near-wall clutter across wall is not recovered with contact cells");
    require(contactOriginal.size()+3==contactPile.size(),"ROI contact recovery never edits input points");
    std::vector<Point> shoulder;
    for(int x=0;x<24;++x)for(int y=0;y<24;++y)if(x>=6||std::abs(y-12)<=x+1)
        for(int j=0;j<4;++j)shoulder.push_back({float(x*.5+.30+j*.03),float(y*.5+.1),2,8});
    RoiOptions shoulderOptions;shoulderOptions.coreRadius=2;shoulderOptions.bridgeDistance=0;shoulderOptions.margin=0;shoulderOptions.minArea=1;
    auto shoulderRoi=extractPileRoi(shoulder,shoulderOptions,&report);
    auto clippedShoulder=extractPileRoi(shoulder,shoulderOptions);
    require(shoulderRoi.valid&&clippedShoulder.valid&&clippedShoulder.contains(.3,6.1),"coherent shoulder is recovered even without a wall hint");
    require(shoulderRoi.contains(Point{.3f,6.1f,2})&&shoulderRoi.contains(Point{1.3f,6.1f,2}),"recover tapered measured shoulder beyond the wall-intersecting cell");
    for(int j=0;j<4;++j)shoulder.push_back({float(.3+j*.03),.1f,2,9});
    auto detachedShoulder=extractPileRoi(shoulder,shoulderOptions,&report);
    require(detachedShoulder.valid&&!detachedShoulder.contains(Point{.3f,.1f,2}),"wall-side restoration cannot jump empty ground into detached clutter");
    std::vector<Point> fragmentScene;
    for(int y=0;y<200;++y)for(int z=2;z<50;++z)fragmentScene.push_back({.05f,y*.1f,z*.1f,3});
    for(int y=60;y<76;++y)for(int z=5;z<25;++z)fragmentScene.push_back({.32f,y*.1f,z*.1f,11});
    for(int y=60;y<76;++y)for(int z=5;z<25;++z)fragmentScene.push_back({2.f,y*.1f,z*.1f,12});
    for(int x=5;x<60;++x)for(int y=40;y<65;++y)fragmentScene.push_back({x*.1f,y*.1f,float(5.-x*.06),7});
    auto fragmentReport=detectAndRemoveWalls(fragmentScene);
    require(fragmentReport.contactFragments>0,"detect short offset residual wall patches beside a supported wall");
    require(std::count_if(fragmentScene.begin(),fragmentScene.end(),
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 以合成強度標記辨識測試幾何，不作實際物件分類。 / Identify test geometry by synthetic intensity tags.
     * @param[in] p 輸入點或點雲（m）。 / Input point or point cloud (m).
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 符合測試標記時為 true。 / True if the synthetic tag matches.
     * @endcond
     */
    [](const Point& p){return p.intensity==11;})<32,"remove residual wall fragment rather than restore it as pile");
    require(std::count_if(fragmentScene.begin(),fragmentScene.end(),
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 以合成強度標記辨識測試幾何，不作實際物件分類。 / Identify test geometry by synthetic intensity tags.
     * @param[in] p 輸入點或點雲（m）。 / Input point or point cloud (m).
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 符合測試標記時為 true。 / True if the synthetic tag matches.
     * @endcond
     */
    [](const Point& p){return p.intensity==12;})==320,"do not extrapolate local refinement to a distant parallel object");
    require(std::count_if(fragmentScene.begin(),fragmentScene.end(),
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 以合成強度標記辨識測試幾何，不作實際物件分類。 / Identify test geometry by synthetic intensity tags.
     * @param[in] p 輸入點或點雲（m）。 / Input point or point cloud (m).
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 符合測試標記時為 true。 / True if the synthetic tag matches.
     * @endcond
     */
    [](const Point& p){return p.intensity==7;})==55*25,"local refinement retains adjacent sloping material");
    WallReport inferredContact;inferredContact.runs={{{0,0,0,6},0,4},{{0,10,0,16},0,4}};
    connectWallEndpoints(inferredContact);
    require(inferredContact.inferredCount==1,"inferred contact regression wall linked");
    std::vector<Point> inferredScene;
    for(int y=70;y<90;++y)for(int z=5;z<25;++z)inferredScene.push_back({.25f,y*.1f,z*.1f,11});
    for(int x=6;x<30;++x)for(int y=70;y<90;++y)inferredScene.push_back({x*.1f,y*.1f,float(2.-x*.03),7});
    require(!inferredContact.isWallPoint({.25f,8,1}),"inferred plane alone does not delete measurements");
    refineInferredWallContacts(inferredScene,inferredContact);
    require(inferredContact.contactFragments>0&&std::count_if(inferredScene.begin(),inferredScene.end(),
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 以合成強度標記辨識測試幾何，不作實際物件分類。 / Identify test geometry by synthetic intensity tags.
     * @param[in] p 輸入點或點雲（m）。 / Input point or point cloud (m).
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 符合測試標記時為 true。 / True if the synthetic tag matches.
     * @endcond
     */
    [](const Point& p){return p.intensity==11;})<40,"local observed planar evidence removes wall fragments beside inferred wall");
    require(std::count_if(inferredScene.begin(),inferredScene.end(),
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 以合成強度標記辨識測試幾何，不作實際物件分類。 / Identify test geometry by synthetic intensity tags.
     * @param[in] p 輸入點或點雲（m）。 / Input point or point cloud (m).
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 符合測試標記時為 true。 / True if the synthetic tag matches.
     * @endcond
     */
    [](const Point& p){return p.intensity==7;})==24*20,"inferred wall refinement preserves sloping material");
    WallOptions noLinks;noLinks.connectGaps=false;
    connectWallEndpoints(inferredContact,noLinks);
    require(inferredContact.inferredCount==0&&inferredContact.isWallPoint({.25f,8,1}),"removing inferred strips preserves appended observed fragment indices");
    std::vector<Point> disabled{{0,0,0}};WallOptions off;off.enabled=false;
    require(!detectAndRemoveWalls(disabled,off).attempted&&disabled.size()==1,"disabled detection preserves input");
    std::cout<<"Wall support, pile contact, finite extent, slope rejection and ROI barrier passed\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
