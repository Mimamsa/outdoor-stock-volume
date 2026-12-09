/**
 * @file roi_test.cpp
 * @brief 合成回歸測試：單料堆 ROI 與有實測支撐的小料堆邊界恢復。 / Single-pile ROI and supported small-pile margin recovery. Test fixtures and assertions.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#include "roi.h"
#include "completion.h"
#include <cmath>
#include <algorithm>
#include <iostream>
#include <stdexcept>
/**
 * @brief 驗證測試條件，失敗時以訊息拋出例外。 / Assert a test condition and throw with its message on failure.
 * @param[in] value 斷言必須成立的條件。 / Condition that must hold.
 * @param[in] text 斷言失敗時的訊息。 / Message used on assertion failure.
 * @par 輸出與副作用 / Output and effects
 * 條件不成立時拋出 std::runtime_error；成功時無回傳值。 / Throws std::runtime_error on failure; otherwise no return value.
 */
static void require(bool value,const char* text){if(!value)throw std::runtime_error(text);}
/**
 * @brief 向合成測試場景加入指定格的測試點。 / Append test points at the specified synthetic scene cell.
 * @param[in,out] points 新增合成測試點的容器。 / Container receiving synthetic test points.
 * @param[in] x 合成格 X 索引。 / Synthetic cell X index.
 * @param[in] y 合成格 Y 索引。 / Synthetic cell Y index.
 * @param[in] z 測試點高度（m）。 / Test point height (m).
 * @par 輸出與副作用 / Output and effects
 * 無回傳值；輸出為上述原地資料更新或物件／繪圖狀態變更。 / No return value; output is the in-place data or object/rendering state update described above.
 */
static void add(std::vector<Point>& points,int x,int y,float z=2) {
    for(int j=0;j<4;++j)points.push_back({float(x*.5+.1+j*.03),float(y*.5+.1),z,8});
}
/** @brief 建立主料堆、鄰堆及可控制的低谷量測。 / Build a primary pile, neighbor and controllable measured saddle.
 * @param[in] valley 連接區高度（m）；負值表示沒有掃到。 / Connecting height (m), negative for unobserved.
 * @param[in] neighbor 是否加入鄰堆。 / Whether to include the neighboring mound.
 * @return 含強度標記的合成公尺制點雲。 / Synthetic point cloud in meters with intensity tags.
 */
static std::vector<Point> adjacentScene(double valley,bool neighbor=true) {
    std::vector<Point> points;
    for(int x=-32;x<33;++x)for(int y=-52;y<49;++y){double px=x*.5+.1,py=y*.5+.1;
        double main=8*(1-(px*px+(py-10)*(py-10))/144.);
        double other=neighbor?4*(1-(px*px+(py+16)*(py+16))/49.):-1.;
        bool connection=std::abs(px)<6&&py>=-10&&py<0;
        double z=std::max({0.,main,other});if(connection){if(valley<0)continue;z=std::max(z,valley);}
        for(int k=0;k<4;++k)points.push_back({float(px+k*.03),float(py),float(z),7});
    }
    return points;
}
/** @brief 驗證相鄰料堆排除、量測低谷與補償屏障。 / Test adjacent-pile separation, observed valleys and completion barriers.
 * @par 輸入 / Input
 * 使用有／無低谷及旋轉平移的合成量測。 / Synthetic observations with/without saddles and rigid transforms.
 * @par 輸出 / Output
 * 無回傳值；條件失敗時拋出 runtime_error。 / No return; throws runtime_error on failure.
 */
static void checkNeighbors() {
    for(double angle:{0.,.63}) {
        auto points=adjacentScene(.45);auto original=points;
        /** @cond LOCAL_CALLBACKS
         * @brief 對測試座標套用共同剛體變換。 / Apply a shared test rigid transform.
         * @param[in] x 原 X（m）。 / Original X (m).
         * @param[in] y 原 Y（m）。 / Original Y (m).
         * @return 旋轉平移後的 XY。 / Rotated and translated XY.
         * @endcond
         */
        auto xy=[&](double x,double y){return std::array<double,2>{1000+std::cos(angle)*x-std::sin(angle)*y,-700+std::sin(angle)*x+std::cos(angle)*y};};
        for(auto& p:points){auto a=xy(p.x,p.y);p.x=float(a[0]);p.y=float(a[1]);}
        RoiOptions options;auto legacy=options;legacy.separateNeighbors=false;
        auto before=extractPileRoi(points,legacy),after=extractPileRoi(points,options);
        auto main=xy(0,10),neighbor=xy(0,-16),shoulder=xy(8,10);
        require(before.valid&&before.contains(neighbor[0],neighbor[1]),"low broad connection reproduces neighboring-pile inclusion");
        require(after.valid&&after.neighborRemovedCells>0&&after.neighborExcludedCells>0,"observed low saddle separates a broad neighboring core");
        require(after.contains(main[0],main[1])&&after.contains(shoulder[0],shoulder[1]),"primary summit and shoulders remain selected");
        require(!after.contains(neighbor[0],neighbor[1])&&after.excludesNeighbor(neighbor[0],neighbor[1]),"neighbor becomes an explicit reconstruction exclusion");
        require(!after.excludesNeighbor(NAN,0)&&!after.excludesNeighbor(1e9,1e9),"exclusion lookup handles invalid and exterior coordinates");
        for(size_t i=0;i<points.size();++i)require(points[i].z==original[i].z&&points[i].intensity==7,"separation never edits observed heights or intensity");
        if(angle==0.) {
            // 在主體內另加一個禁區，確保細補洞也不能把排除格補回。
            // Add an internal probe exclusion to exercise fine-hole barriers as well.
            auto guarded=after;
            for(size_t y=0;y<guarded.height;++y)for(size_t x=0;x<guarded.width;++x){double px=guarded.x0+(x+.5)*guarded.cellSize,py=guarded.y0+(y+.5)*guarded.cellSize;
                if(px>1001&&px<1003&&py>-692&&py<-690)guarded.neighborExclusion[y*guarded.width+x]=1;
            }
            auto completion=completePile(points,guarded);
            require(completion.valid,"primary mound remains reconstructible after neighbor separation");
            for(const auto* group:{&completion.local,&completion.model})for(const auto& p:*group)
                require(!guarded.excludesNeighbor(p.x,p.y),"coarse, local and model completion cannot reenter an excluded basin");
        }
    }
    auto noValley=extractPileRoi(adjacentScene(2.));
    require(noValley.valid&&noValley.neighborExclusion.empty(),"high continuous saddle is not interpreted as a separating ground valley");
    auto unseen=extractPileRoi(adjacentScene(-1.));
    require(unseen.valid&&unseen.neighborExclusion.empty(),"unobserved gaps are never evidence of low ground");
    auto single=extractPileRoi(adjacentScene(0.,false));
    require(single.valid&&single.neighborExclusion.empty(),"a single broad mound is unchanged by neighbor competition");
    auto small=adjacentScene(.45);for(auto& p:small){p.x*=.2f;p.y*=.2f;p.z*=.15f;}
    auto smallRoi=extractPileRoi(small);
    require(smallRoi.valid&&smallRoi.neighborExclusion.empty(),"small low mounds retain the existing adaptive recovery policy");
}
/** @brief 驗證大料堆被開運算切掉的轉角側坡與牆狀長條。 / Test an eroded large-pile flank and thin attachments.
 * @par 輸入 / Input
 * 使用旋轉平移、連續側坡、缺測空白與多層量測。 / Rotated/translated flanks, unobserved gaps and mixed layers.
 * @par 輸出 / Output
 * 無回傳值；斷言失敗時拋出 runtime_error。 / No return; throws on failed assertions.
 */
static void checkLargeFlank() {
    for(double angle:{0.,.63})for(bool mixed:{false,true})for(bool noisy:{false,true}) {
        std::vector<Point> points;
        for(int x=0;x<40;++x)for(int y=0;y<32;++y){
            bool core=x<20&&y<20,flank=(x>=20&&y<6)||(x>=34&&y<32);
            if(!core&&!flank)continue;
            for(int a=0;a<4;++a)for(int b=0;b<4;++b){float px=x*.5f+.05f+a*.12f,py=y*.5f+.05f+b*.12f;
                float z=1.5f+.02f*px+.01f*py;
                points.push_back({px,py,z,8});if(mixed&&flank)points.push_back({px,py,z+1.5f,8});
            }
            if(noisy&&flank)for(int j=0;j<2;++j)points.push_back({x*.5f+.08f+j*.22f,y*.5f+.1f+j*.2f,20,2});
        }
        // A separate broad patch across measured empty ground must not be recovered.
        for(int x=42;x<50;++x)for(int y=10;y<22;++y)for(int a=0;a<4;++a)for(int b=0;b<4;++b)
            points.push_back({x*.5f+.05f+a*.12f,y*.5f+.05f+b*.12f,1.8f,8});
        for(int x=40;x<42;++x)for(int y=0;y<32;++y)for(int a=0;a<4;++a)for(int b=0;b<4;++b)
            points.push_back({x*.5f+.05f+a*.12f,y*.5f+.05f+b*.12f,0,8});
        auto original=points;
        for(auto& p:points){double x=p.x,y=p.y;p.x=float(1000+std::cos(angle)*x-std::sin(angle)*y);p.y=float(-700+std::sin(angle)*x+std::cos(angle)*y);}
        auto roi=extractPileRoi(points);
        double x=18,y=13,px=1000+std::cos(angle)*x-std::sin(angle)*y,py=-700+std::sin(angle)*x+std::cos(angle)*y;
        require(roi.valid&&!roi.coreAdapted,"large flank retains full-size core selection");
        RoiOptions conservative;conservative.recoverMeasuredBoundary=false;auto wallCore=extractPileRoi(points,conservative);
        require(wallCore.valid&&!wallCore.contains(px,py),"preliminary wall evidence keeps the conservative core independently of final recovery");
        require(roi.contains(px,py)!=mixed,"coherent corner flank survives beyond the old growth radius, mixed layers do not");
        if(noisy&&!mixed){Point noise{18.08f,13.1f,20,2};double nx=noise.x,ny=noise.y;
            noise.x=float(1000+std::cos(angle)*nx-std::sin(angle)*ny);noise.y=float(-700+std::sin(angle)*nx+std::cos(angle)*ny);
            require(!roi.contains(noise),"robust recovery does not reintroduce the rejected high contaminant");
            Point measured{noise.x,noise.y,1.5f+.02f*18.08f+.01f*13.1f,8};
            require(roi.contains(measured),"surface band retains the supported measured layer in the contaminated cell");}
        x=14;y=12;px=1000+std::cos(angle)*x-std::sin(angle)*y;py=-700+std::sin(angle)*x+std::cos(angle)*y;
        require(!roi.contains(px,py),"recovered measured flanks do not fill exterior missing space with a hull");
        x=23;y=8;px=1000+std::cos(angle)*x-std::sin(angle)*y;py=-700+std::sin(angle)*x+std::cos(angle)*y;
        require(!roi.contains(px,py),"observed bare ground blocks reconstruction into a detached broad surface");
        for(size_t i=0;i<points.size();++i)require(points[i].z==original[i].z&&points[i].intensity==original[i].intensity,"ROI recovery never alters source height or intensity");
    }
}
/**
 * @brief 執行 roi 模組的合成回歸測試，失敗時印出原因。 / Run synthetic regression checks for roi, printing the failure reason.
 * @par 輸入 / Input
 * 無顯式參數；成員函數讀取目前物件狀態。 / No explicit parameters; methods use current object state.
 * @return 0 表示全部斷言通過；1 表示捕捉到測試失敗。 / Zero if all assertions pass; one for a caught test failure.
 */
int main(){try {
    RoiOptions options;options.bridgeDistance=0;options.coreRadius=0;options.margin=0;options.minArea=1;
    std::vector<Point> ring;
    for(int x=-10;x<10;++x)for(int y=-10;y<10;++y)if(std::abs(x)>=6||std::abs(y)>=6)add(ring,x,y);
    add(ring,50,50); // separate small clutter
    auto result=extractPileRoi(ring,options);
    require(result.valid&&result.contains(0,0),"enclosed large hole included");
    require(!result.contains(25.1,25.1)&&!result.contains(NAN,0),"small detached clutter and invalid coordinates excluded");
    require(result.missingArea>20&&result.pointCount==ring.size()-4,"missing coverage tracked without inventing points");
    require(!result.boundary.empty(),"ROI outline available");
    std::vector<Point> opened;
    for(int x=-10;x<10;++x)for(int y=-10;y<10;++y)
        if((std::abs(x)>=6||std::abs(y)>=6)&&!(x>=0&&std::abs(y)<3))add(opened,x,y);
    auto open=extractPileRoi(opened,options);
    require(open.valid&&!open.contains(0,0),"large exterior opening not silently filled by hull");
    std::vector<Point> gap;
    for(int x=0;x<20;++x)for(int y=0;y<10;++y)if(x!=10)add(gap,x,y);
    options.bridgeDistance=.5;
    auto bridged=extractPileRoi(gap,options);
    require(bridged.valid&&bridged.contains(5.1,2.1)&&bridged.contains(9.1,2.1),"small gap bridges split pile");
    std::vector<Point> attached;
    for(int x=0;x<20;++x)for(int y=0;y<20;++y)add(attached,x,y);
    for(int x=20;x<100;++x)for(int y=8;y<10;++y)add(attached,x,y);
    auto coreOptions=options;coreOptions.coreRadius=1.;
    auto core=extractPileRoi(attached,coreOptions);
    require(core.valid&&core.contains(2,2)&&!core.contains(30,4.1),"thin attached wall does not expand pile ROI");
    std::vector<Point> smallPile;
    for(int x=0;x<9;++x)for(int y=0;y<12;++y)add(smallPile,x,y,1.2f);
    RoiOptions automatic;
    auto small=extractPileRoi(smallPile,automatic);
    require(small.valid&&small.coreAdapted&&small.usedCoreRadius<3&&small.usedCoreRadius>=1&&small.contains(2,2),"adapt oversized opening to a small supported pile");
    require(small.eligibleSeedCells==108&&small.seedCells*.25>=automatic.minArea,"fallback retains height, density and minimum observed area requirements");
    std::vector<Point> shoulder=smallPile;
    for(int x=9;x<14;++x)for(int y=4;y<8;++y)add(shoulder,x,y,.65f);
    for(int x=14;x<60;++x)for(int y=5;y<7;++y)add(shoulder,x,y,.65f);
    add(shoulder,22,20,.65f); // detached clutter near the growing footprint
    auto restored=extractPileRoi(shoulder,automatic);
    require(restored.valid&&restored.coreAdapted&&restored.contains(6.6,2.6),"adaptive core restores measured shoulder before toe margin");
    require(!restored.contains(20.1,2.6)&&!restored.contains(11.1,10.1),"bounded reconstruction rejects long attachments and detached clutter");
    auto fixed=automatic;fixed.adaptiveCore=false;
    auto lowLobe=smallPile;
    for(int x=2;x<7;++x)for(int y=12;y<20;++y)add(lowLobe,x,y,.28f);
    for(int y=14;y<19;++y){for(int k=0;k<4;++k)add(lowLobe,1,y,.01f);add(lowLobe,1,y,.2f);}
    for(int x=30;x<35;++x)for(int y=30;y<35;++y)add(lowLobe,x,y,.28f);
    auto low=extractPileRoi(lowLobe,automatic);
    require(low.valid&&low.lowCells>0&&low.contains(2.1,9.6),"recover a supported low lobe that cannot form 0.4 m seeds");
    require(!low.contains(16,16),"do not jump bare ground to a detached low cluster");
    require(low.contains(.6,8.1)&&!low.contains(.1,8.1),"recover one mixed-ground toe ring without recursive outward expansion");
    auto smallHighLobe=smallPile;
    for(int x=2;x<7;++x)for(int y=12;y<20;++y)add(smallHighLobe,x,y,.65f);
    auto highLobe=extractPileRoi(smallHighLobe,automatic);
    require(highLobe.valid&&highLobe.lowCells>0&&highLobe.contains(2.1,9.6),"recover a narrow supported lobe even when its top exceeds the seed threshold");
    auto slopingLobe=smallPile,mixedLobe=smallPile;
    for(int x=2;x<7;++x)for(int y=12;y<20;++y)for(int a=0;a<4;++a)for(int b=0;b<4;++b){
        float dx=.05f+a*.12f,dy=.05f+b*.12f,px=x*.5f+dx,py=y*.5f+dy;
        slopingLobe.push_back({px,py,.16f+1.1f*dx+.1f*dy,8});
        mixedLobe.push_back({px,py,.2f,8});mixedLobe.push_back({px,py,.8f,8});
    }
    auto slope=extractPileRoi(slopingLobe,automatic),mixed=extractPileRoi(mixedLobe,automatic);
    require(slope.valid&&slope.contains(2.1,9.6),"a coherent slope exceeding the fixed height range remains part of the lobe");
    require(mixed.valid&&!mixed.contains(2.1,9.6),"multiple height layers fail the slope-continuity exception");
    // A genuine toe can occupy far less than 20% of a coarse ground cell.
    // Repeat at two sampling densities and under a rotated/translated frame.
    for(int density:{4,5})for(bool rotate:{false,true}) {
        auto fine=smallPile;
        for(int x=2;x<7;++x)for(int y=12;y<20;++y)for(int a=0;a<density;++a)for(int b=0;b<density;++b)
            fine.push_back({x*.5f+.05f+a*.36f/(density-1),y*.5f+.05f+b*.36f/(density-1),.28f,8});
        for(int a=0;a<10;++a)for(int b=0;b<10;++b)fine.push_back({2.01f+a*.045f,10.01f+b*.045f,.01f,8});
        Point toe{2.1f,10.02f,.25f},chain{2.1f,10.20f,.25f},floating{2.12f,10.04f,.6f};
        fine.push_back(toe);fine.push_back(chain);fine.push_back(floating);
        /**
         * @cond LOCAL_CALLBACKS
         * @brief 依測試開關旋轉及平移點座標。 / Rotate and translate a point when enabled by the test.
         * @param[in] p 輸入點或點雲（m）。 / Input point or point cloud (m).
         * @par 輸入與捕獲 / Input and captures
         * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
         * @return 變換後點，Z 與強度不變。 / Transformed point with Z and intensity unchanged.
         * @endcond
         */
        auto transform=[&](Point p){return rotate?Point{20-p.y,p.x-10,p.z,p.intensity}:p;};
        for(auto& p:fine)p=transform(p);toe=transform(toe);chain=transform(chain);floating=transform(floating);
        auto precise=extractPileRoi(fine,automatic);
        require(precise.valid&&precise.fringePoints.size()==1&&precise.contains(toe),"point continuity restores minority toe regardless of pose or sampling density");
        require(!precise.contains(chain)&&!precise.contains(floating),"frozen support prevents outward chains and rejects high returns in the same fine XY cell");
        require(precise.contains(toe.x,toe.y),"fine boundary footprint available to XY queries");
        require(precise.area>0&&!precise.boundary.empty(),"fine boundary retains area and visualization outline");
        auto supportOnly=fine;supportOnly.resize(supportOnly.size()-3);
        auto coarse=extractPileRoi(supportOnly,automatic);
        /**
         * @cond LOCAL_CALLBACKS
         * @brief 累加 ROI 輪廓線段長度。 / Sum ROI boundary segment lengths.
         * @param[in] r ROI 或補償結果，依參數型別區分。 / ROI or completion result, as indicated by type.
         * @par 輸入與捕獲 / Input and captures
         * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
         * @return 周長（m）。 / Perimeter (m).
         * @endcond
         */
        auto perimeter=[](const RoiResult& r){double length=0;for(const auto& e:r.boundary)length+=std::hypot(double(e[2])-e[0],double(e[3])-e[1]);return length;};
        require(std::abs(precise.area-coarse.area-.01)<1e-6,"fine fringe contributes 0.01 m2 rather than a full coarse cell");
        require(std::abs(perimeter(precise)-perimeter(coarse)-.2)<1e-4,"outline follows the attached fine cell without an internal seam");
    }
    // Three connected half-meter cells can be a genuine small lobe, not clutter.
    // Keep the broad-core minimum unchanged, and test the former threshold too.
    for(bool rotate:{false,true}) {
        auto compact=smallPile;
        for(int x=3;x<6;++x)add(compact,x,14,.28f); // 0.75 m² supported lobe.
        for(int y=4;y<6;++y)add(compact,11,y,.28f); // Only two cells: unsupported speckle.
        for(int x=25;x<28;++x)add(compact,x,25,.28f); // Three detached cells.
        /**
         * @cond LOCAL_CALLBACKS
         * @brief 依測試開關旋轉及平移點座標。 / Rotate and translate a point when enabled by the test.
         * @param[in] p 輸入點或點雲（m）。 / Input point or point cloud (m).
         * @par 輸入與捕獲 / Input and captures
         * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
         * @return 變換後點，Z 與強度不變。 / Transformed point with Z and intensity unchanged.
         * @endcond
         */
        auto transform=[&](Point p){return rotate?Point{20-p.y,p.x-10,p.z,p.intensity}:p;};
        for(auto& p:compact)p=transform(p);
        auto previous=automatic;previous.minRecoveryArea=1.;
        auto old=extractPileRoi(compact,previous),recovered=extractPileRoi(compact,automatic);
        Point lobe=transform({2.1f,7.1f,.28f}),tiny=transform({5.6f,2.1f,.28f});
        Point detached=transform({12.6f,12.6f,.28f});
        require(old.valid&&recovered.valid&&!old.contains(lobe)&&recovered.contains(lobe),"0.75 m2 supported lobe survives after parameter adjustment in either orientation");
        require(!recovered.contains(tiny)&&!recovered.contains(detached),"smaller speckle and detached patches remain excluded");
        require(recovered.seedCells==old.seedCells&&recovered.usedCoreRadius==old.usedCoreRadius,"lobe recovery does not relax the main core");
    }
    auto invalidRecovery=automatic;invalidRecovery.minRecoveryArea=0;
    require(!extractPileRoi(smallPile,invalidRecovery).valid,"recovery area must be positive");
    auto groundNoise=smallPile;
    for(int x=2;x<7;++x)for(int y=12;y<22;++y){for(int k=0;k<4;++k)add(groundNoise,x,y,.01f);add(groundNoise,x,y,.28f);}
    auto guarded=extractPileRoi(groundNoise,automatic);
    require(guarded.valid&&!guarded.contains(2.1,10.6)&&guarded.lowCells==0,"minority floating returns over bare ground cannot grow the ROI");
    auto erased=extractPileRoi(smallPile,fixed);
    require(!erased.valid&&erased.eligibleSeedCells==108&&!erased.error.isEmpty(),"fixed 3 m opening reproduces small-pile failure with diagnostics");
    std::vector<Point> largePile;for(int x=0;x<30;++x)for(int y=0;y<30;++y)add(largePile,x,y);
    auto large=extractPileRoi(largePile,automatic),largeFixed=extractPileRoi(largePile,fixed);
    require(large.valid&&!large.coreAdapted&&large.usedCoreRadius==3&&large.mask==largeFixed.mask&&large.pointCount==largeFixed.pointCount,"successful original scale remains unchanged");
    std::vector<Point> narrow;for(int x=0;x<120;++x)for(int y=0;y<6;++y)add(narrow,x,y);
    require(!extractPileRoi(narrow,automatic).valid,"fallback does not rescue elongated wall-like strips");
    std::vector<Point> tiny;for(int x=0;x<5;++x)for(int y=0;y<5;++y)add(tiny,x,y);
    require(!extractPileRoi(tiny,automatic).valid,"fallback cannot bypass minimum supported area");
    std::vector<Point> flat;
    for(int x=0;x<20;++x)for(int y=0;y<20;++y)add(flat,x,y,0);
    require(!extractPileRoi(flat).valid,"ground-only scene has no ROI");
    require(!extractPileRoi({}).valid,"empty scene rejected");
    auto invalid=options;invalid.cellSize=0;require(!extractPileRoi(ring,invalid).valid,"invalid options rejected");
    std::vector<Point> extreme{{-1e7f,0,2},{1e7f,0,2}};
    require(!extractPileRoi(extreme).valid,"oversized grid rejected safely");
    checkNeighbors();
    checkLargeFlank();
    std::cout<<"ROI holes, exterior gaps, bridge, negative coordinates, support and bounds passed\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
