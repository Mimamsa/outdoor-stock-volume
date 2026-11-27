/**
 * @file wall_links_test.cpp
 * @brief 合成回歸測試：有幾何及料堆支撐的有限牆端點補接。 / Finite wall-endpoint linking with geometric and pile support. Test fixtures and assertions.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#include "walls.h"
#include "roi.h"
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
 * @brief 建立指定端點與固定高度的測試牆段。 / Construct a test wall run with specified endpoints and fixed heights.
 * @param[in] x0 起點 X / Start X（m）.
 * @param[in] y0 起點 Y / Start Y（m）.
 * @param[in] x1 終點 X / End X（m）.
 * @param[in] y1 終點 Y / End Y（m）.
 * @return 合成測試資料；不讀寫驗證點雲。 / Synthetic test data without reading or writing validation scans.
 */
static WallRun run(double x0,double y0,double x1,double y1){return {{{x0,y0,x1,y1}},.1,4};}
/**
 * @brief 執行 wall_links 模組的合成回歸測試，失敗時印出原因。 / Run synthetic regression checks for wall_links, printing the failure reason.
 * @par 輸入 / Input
 * 無顯式參數；成員函數讀取目前物件狀態。 / No explicit parameters; methods use current object state.
 * @return 0 表示全部斷言通過；1 表示捕捉到測試失敗。 / Zero if all assertions pass; one for a caught test failure.
 */
int main(){try {
    WallReport report;report.runs={run(0,0,10,0),run(30,0,40,0)};
    connectWallEndpoints(report);
    require(report.inferredCount==1&&std::abs(report.inferredLength-20)<1e-6,"connect aligned facing endpoints across unseen wall gap");
    require(report.blocksXY(20,0,.5)&&!report.blocksXY(20,4,.5),"inferred strip is a finite ROI barrier");
    require(!report.isWallPoint({20,0,2}),"inferred walls never classify measured pile points for deletion");
    connectWallEndpoints(report);require(report.inferredCount==1&&report.strips.size()==1,"reconnection does not chain or duplicate inferred evidence");
    WallOptions disabled;disabled.connectGaps=false;connectWallEndpoints(report,disabled);require(report.inferredCount==0&&!report.blocksXY(20,0,.5),"disable clears inferred barriers");
    WallOptions limited;limited.maxGap=10;connectWallEndpoints(report,limited);require(report.inferredCount==0,"maximum gap respected");
    WallReport parallel;parallel.runs={run(0,0,10,0),run(30,5,40,5)};connectWallEndpoints(parallel);require(parallel.inferredCount==0,"offset parallel walls are not collinear continuations");
    std::vector<Point> pile;
    for(int x=1;x<20;++x)for(int y=1;y<9;++y)pile.push_back({float(x),float(y),2});
    WallReport open;open.runs={run(0,0,0,10),run(20,0,20,10)};
    connectWallEndpoints(open,{},pile);require(open.inferredCount==0,"two parallel walls alone do not prove an end wall exists");
    WallReport u;u.runs={run(0,0,0,10),run(20,0,20,10),run(0,0,20,0)};
    connectWallEndpoints(u,{},pile);require(u.inferredCount==1&&u.blocksXY(10,10,.5),"close missing end of measured U only with one-sided pile support");
    auto split=pile;for(int x=1;x<20;++x)for(int y=11;y<19;++y)split.push_back({float(x),float(y),2});
    WallReport cut;cut.runs=u.runs;connectWallEndpoints(cut,{},split);require(cut.inferredCount==0,"do not cut through observed pile support on both sides");
    WallReport crossed;crossed.runs={run(0,0,10,0),run(30,0,40,0),run(20,-10,20,10)};
    connectWallEndpoints(crossed);require(crossed.inferredCount==0,"do not connect through a measured crossing wall");
    // 強共線牆缺口旁的初步 ROI 可包含低處道路；旋轉與平移不得改變判斷。
    // A preliminary ROI beside a collinear gap may include a low road; rigid XY transforms must preserve decisions.
    for(double angle:{0.,.63}) {
        WallReport gap;gap.runs={run(0,0,8,0),run(24,0,32,0)};
        std::vector<Point> contaminated;
        for(int x=1;x<=25;++x)for(int y=1;y<=16;++y)contaminated.push_back({float(x),float(y)*.4f,8});
        for(int x=1;x<=20;++x)for(int y=1;y<=3;++y)contaminated.push_back({float(x),-float(y),1.5});
        /**
         * @cond LOCAL_CALLBACKS
         * @brief 對合成場景施加 XY 剛體變換。 / Apply a rigid XY transform to the synthetic scene.
         * @param[in,out] x X 座標，更新為旋轉平移後的值（m）。 / X coordinate updated in place (m).
         * @param[in,out] y Y 座標，更新為旋轉平移後的值（m）。 / Y coordinate updated in place (m).
         * @par 輸出 / Output
         * 無回傳值；以捕獲的 angle 旋轉後平移。 / No return value; rotate by captured angle, then translate.
         * @endcond
         */
        auto transform=[&](double& x,double& y){double ox=x,oy=y;x=31+std::cos(angle)*ox-std::sin(angle)*oy;y=-17+std::sin(angle)*ox+std::cos(angle)*oy;};
        for(auto& r:gap.runs){transform(r.line[0],r.line[1]);transform(r.line[2],r.line[3]);}
        for(auto& p:contaminated){double x=p.x,y=p.y;transform(x,y);p.x=float(x);p.y=float(y);}
        auto original=contaminated;
        connectWallEndpoints(gap,{},contaminated);
        require(gap.inferredCount==1&&std::abs(gap.inferredLength-16)<1e-6,"strong continuation survives low environmental contamination and rigid transforms");
        double x=16,y=0;transform(x,y);
        require(gap.blocksXY(x,y,.5),"new gap becomes a finite ROI barrier");
        require(!gap.isWallPoint({float(x),float(y),2}),"elevated-evidence inference still cannot delete measurements");
        double sx=16,sy=4,tx=16,ty=-4;transform(sx,sy);transform(tx,ty);
        require(gap.crossesXY(sx,sy,tx,ty),"new wall prevents ROI contact growth and filling across the gap");
        require(contaminated.size()==original.size()&&contaminated.back().z==original.back().z,"support measurements stay unchanged");
        auto insufficient=gap;auto low=contaminated;
        for(auto& p:low)if(p.z>4)p.z=3;
        connectWallEndpoints(insufficient,{},low);
        require(insufficient.inferredCount==0,"low piles alone cannot invoke the elevated-evidence fallback");
        auto sparse=gap;auto few=contaminated;
        for(size_t i=20;i<400;++i)few[i].z=3;
        connectWallEndpoints(sparse,{},few);
        require(sparse.inferredCount==0,"a few high outliers cannot supply continuation evidence");
        auto both=gap;auto tallBoth=contaminated;
        for(size_t i=400;i<tallBoth.size();++i)tallBoth[i].z=8;
        connectWallEndpoints(both,{},tallBoth);
        require(both.inferredCount==0,"substantial elevated material on both sides forbids continuation");
        auto minority=gap;auto opposite=contaminated;
        for(size_t i=0;i<400;++i)opposite[i].z=3;
        for(size_t i=400;i<opposite.size();++i)opposite[i].z=8;
        connectWallEndpoints(minority,{},opposite);
        require(minority.inferredCount==0,"elevated evidence must agree with the original majority side");
        auto offset=gap;
        double dx=-std::sin(angle)*.5,dy=std::cos(angle)*.5;
        offset.runs[1].line[1]+=dy;offset.runs[1].line[3]+=dy;
        offset.runs[1].line[0]+=dx;offset.runs[1].line[2]+=dx;
        connectWallEndpoints(offset,{},contaminated);
        require(offset.inferredCount==0,"height evidence cannot override the strict lateral alignment limit");
        auto clipped=gap;WallOptions shorter;shorter.maxGap=10;
        connectWallEndpoints(clipped,shorter,contaminated);
        require(clipped.inferredCount==0,"elevated evidence never bypasses the maximum gap");
    }
    // 兩側近似相向但不共線時，以實測向外交會點重建平緩轉角。
    // Nearly facing noncollinear runs reconstruct a shallow corner from observed outward rays.
    for(double angle:{0.,.63}) {
        WallReport bent;bent.runs={run(0,0,10,0),run(40,5,30,3)};
        std::vector<Point> support;
        for(int x=11;x<30;++x)for(int y=-10;y<-1;++y)support.push_back({float(x),float(y),3});
        /** @cond LOCAL_CALLBACKS
         * @brief 對牆及支撐施加共同剛體變換。 / Apply a shared rigid transform to walls and support.
         * @param[in,out] x X（m），更新為變換後值。 / X (m), updated in place.
         * @param[in,out] y Y（m），更新為變換後值。 / Y (m), updated in place.
         * @par 輸出 / Output
         * 無回傳值；以捕獲的角度旋轉平移。 / No return; rotates and translates by captured angle.
         * @endcond
         */
        auto transform=[&](double& x,double& y){double px=x,py=y;x=300+std::cos(angle)*px-std::sin(angle)*py;y=-200+std::sin(angle)*px+std::cos(angle)*py;};
        for(auto& r:bent.runs){transform(r.line[0],r.line[1]);transform(r.line[2],r.line[3]);}
        for(auto& p:support){double x=p.x,y=p.y;transform(x,y);p.x=float(x);p.y=float(y);}
        connectWallEndpoints(bent,{},support);
        require(bent.inferredCount==2&&std::abs(bent.inferredLength-(5+std::hypot(15.,3.)))<1e-6,"shallow corner follows both observed wall directions");
        double x=20,y=1;transform(x,y);require(bent.blocksXY(x,y,.1),"inferred corner leg becomes a finite ROI barrier");
        require(!bent.isWallPoint({float(x),float(y),2}),"corner hypothesis never deletes measured material");
        double insideX=20,insideY=-2,outsideX=20,outsideY=4;transform(insideX,insideY);transform(outsideX,outsideY);
        require(bent.crossesXY(insideX,insideY,outsideX,outsideY),"inferred corner blocks growth across the missing wall");
        connectWallEndpoints(bent,{},support);require(bent.inferredCount==2&&bent.strips.size()==2,"repeated corner inference never chains or duplicates evidence");
        auto limited=bent;WallOptions budget;budget.maxGap=20;connectWallEndpoints(limited,budget,support);
        require(limited.inferredCount==0,"corner total path length respects the gap budget");
        auto unsupported=bent;connectWallEndpoints(unsupported,{},{});require(unsupported.inferredCount==0,"a noncollinear corner needs measured pile support");
        auto crossing=bent;double ax=12,ay=-5,bx=12,by=5;transform(ax,ay);transform(bx,by);crossing.runs.push_back(run(ax,ay,bx,by));
        connectWallEndpoints(crossing,{},support);require(crossing.inferredCount==0,"corner paths cannot intersect an observed wall");
        auto splitSupport=support;
        for(int px=16;px<27;++px)for(int py=5;py<10;++py){double x=px,y=py;transform(x,y);splitSupport.push_back({float(x),float(y),3});}
        auto cut=bent;connectWallEndpoints(cut,{},splitSupport);require(cut.inferredCount==0,"corner cannot cut through a pile supported on both sides");
        auto shortRun=bent;double ax2=8,ay2=0,bx2=10,by2=0;transform(ax2,ay2);transform(bx2,by2);shortRun.runs[0]=run(ax2,ay2,bx2,by2);
        connectWallEndpoints(shortRun,{},support);require(shortRun.inferredCount==0,"short fragments cannot determine a long corner extrapolation");
    }
    WallReport localCut;localCut.runs={run(0,0,10,0),run(65,7.5,55,5.5)};
    std::vector<Point> below;
    for(int x=11;x<55;++x)for(int y=-20;y<-1;++y)below.push_back({float(x),float(y),3});
    for(int i=0;i<25;++i)below.push_back({float(26+i*.05),1,3});
    connectWallEndpoints(localCut,{},below);
    require(localCut.inferredCount==0,"finite corner legs cannot cut a local material wedge even when the direct chord is one-sided");
    WallReport backward;backward.runs={run(0,0,10,0),run(40,1,30,2)};connectWallEndpoints(backward,{},below);
    require(backward.inferredCount==0,"wall rays must intersect forward within the unseen gap");
    // 整合驗證：缺口使低處環境與主要料面連通，補牆後 ROI 應留在料堆側。
    // Integration: a gap joins low environmental support to the pile; linking must restore the ROI barrier.
    WallReport enclosure;
    enclosure.runs={run(0,0,8,0),run(24,0,32,0),run(0,0,0,14),run(32,0,32,14),run(0,14,32,14)};
    for(const auto& r:enclosure.runs) {
        double dx=r.line[2]-r.line[0],dy=r.line[3]-r.line[1],length=std::hypot(dx,dy);
        dx/=length;dy/=length;double nx=-dy,ny=dx;
        double t0=-dx*r.line[0]-dy*r.line[1],t1=-dx*r.line[2]-dy*r.line[3];
        enclosure.strips.push_back({{nx,ny,0,-nx*r.line[0]-ny*r.line[1]},std::min(t0,t1),std::max(t0,t1),r.z0,r.z1,false});
    }
    std::vector<Point> roiScene;
    for(int x=0;x<128;++x)for(int y=0;y<56;++y)roiScene.push_back({float(x*.25+.125),float(y*.25+.125),8});
    for(int x=40;x<72;++x)for(int y=-32;y<0;++y)roiScene.push_back({float(x*.25+.125),float(y*.25+.125),1.5});
    auto leaking=extractPileRoi(roiScene,{},&enclosure);
    require(leaking.valid&&leaking.contains(14,-5),"initial ROI reproduces leakage through an unobserved wall gap");
    connectWallEndpoints(enclosure,{},roiScene);
    auto contained=extractPileRoi(roiScene,{},&enclosure);
    require(enclosure.inferredCount==1&&contained.valid,"supported continuation yields a usable recomputed ROI");
    require(contained.contains(14,5)&&!contained.contains(14,-5),"recomputed ROI keeps real material and excludes the low external patch");
    std::cout<<"Endpoint gap continuation, conservative U closure, provenance and barriers passed\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
