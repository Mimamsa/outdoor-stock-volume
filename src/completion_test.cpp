/**
 * @file completion_test.cpp
 * @brief 合成回歸測試：形狀先驗、缺測料面求解、平直化與補洞串接。 / Shape priors, missing-surface solving, flattening and gap-fill orchestration. Test fixtures and assertions.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#include "completion.h"
#include "volume.h"
#include "roi.h"
#include "objects.h"
#include "walls.h"
#include <QTemporaryDir>
#include <fstream>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>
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
 * @brief 計算合成料面的已知高度，供回歸測試比較。 / Evaluate the known synthetic surface height for regression checks.
 * @param[in] x 查詢 X 座標（m）。 / Query X coordinate (m).
 * @param[in] y 查詢 Y 座標（m）。 / Query Y coordinate (m).
 * @return 合成料面高度（m）。 / Synthetic surface height (m).
 */
static double mound(double x,double y){return 10*std::max(0.,1-std::sqrt(x*x/225+y*y/144));}
/**
 * @brief 建立具有可控制缺測或幾何變換的合成點雲。 / Build a synthetic cloud with controlled missing data or geometric transforms.
 * @param[in] partial 是否移除部分頂部或背面量測。 / Whether to omit part of the top or back surface.
 * @return 合成測試資料；不讀寫驗證點雲。 / Synthetic test data without reading or writing validation scans.
 */
static std::vector<Point> scene(bool partial) {
    std::vector<Point> points;
    for(int x=-64;x<64;++x)for(int y=-52;y<52;++y)for(double offset:{.08,.16}) {
        double px=x*.25+offset,py=y*.25+.12,r=std::sqrt(px*px/225+py*py/144);
        if(partial&&r<1&&(r<.35||py>4))continue;
        points.push_back({float(px),float(py),float(mound(px,py)),7});
    }
    return points;
}
/**
 * @brief 建立對應合成場景的測試 ROI。 / Construct the test ROI for the synthetic scene.
 * @param[in] partial 是否移除部分頂部或背面量測。 / Whether to omit part of the top or back surface.
 * @return 合成測試資料；不讀寫驗證點雲。 / Synthetic test data without reading or writing validation scans.
 */
static RoiResult roiFor(bool partial) {
    RoiResult roi;roi.valid=true;roi.x0=-16;roi.y0=-13;roi.cellSize=.5;roi.width=64;roi.height=52;roi.mask.resize(roi.width*roi.height);
    roi.low={-15,-12,0};roi.high={15,12,10};
    for(size_t y=0;y<roi.height;++y)for(size_t x=0;x<roi.width;++x){double px=roi.x0+(x+.5)*.5,py=roi.y0+(y+.5)*.5,r=std::sqrt(px*px/225+py*py/144);roi.mask[y*roi.width+x]=r<1&&(!partial||(r>=.35&&py<=4));}
    return roi;
}
/**
 * @brief 執行 completion 模組的合成回歸測試，失敗時印出原因。 / Run synthetic regression checks for completion, printing the failure reason.
 * @par 輸入 / Input
 * 無顯式參數；成員函數讀取目前物件狀態。 / No explicit parameters; methods use current object state.
 * @return 0 表示全部斷言通過；1 表示捕捉到測試失敗。 / Zero if all assertions pass; one for a caught test failure.
 */
int main(){try {
    auto input=scene(true),original=input;auto roi=roiFor(true);
    CompletionOptions coarseOnly;coarseOnly.smallGaps=false;coarseOnly.largeGaps=false;coarseOnly.wallSeams=false;
    auto result=completePile(input,roi,nullptr,coarseOnly);
    require(result.valid,"complete truncated top and missing side");
    require(result.allocatedCells>result.activeCells,"bbox contains inactive cells outside the actual surface");
    auto bounded=coarseOnly;bounded.maxCells=(result.allocatedCells+result.activeCells)/2;
    auto compact=completePile(input,roi,nullptr,bounded);
    require(compact.valid&&compact.activeCells<=bounded.maxCells&&compact.allocatedCells>bounded.maxCells,"resource budget counts the supported surface instead of empty bounding cells");
    require(compact.model.size()==result.model.size()&&compact.local.size()==result.local.size(),"active-domain budgeting preserves reconstruction resolution");
    require(!result.local.empty()&&!result.model.empty(),"separate local and model-supported completion");
    double centerHeight=-1;size_t back=0;std::map<std::pair<int,int>,bool> occupied;
    for(const auto& p:input)occupied[{int(std::floor(p.x/.25)),int(std::floor(p.y/.25))}]=true;
    for(const auto* group:{&result.local,&result.model})for(const auto& p:*group){
        require(!occupied.count({int(std::floor(p.x/.25)),int(std::floor(p.y/.25))}),"never overwrite observed XY cells including free ground");
        require(std::isfinite(p.z)&&p.z>=0&&std::isnan(p.intensity),"finite nonnegative estimates with missing intensity");
        if(std::hypot(p.x,p.y)<.4)centerHeight=std::max(centerHeight,double(p.z));
        back+=p.y>5;
    }
    require(centerHeight>9&&centerHeight<11&&back>100,"recover synthetic summit and unseen backside");
    require(result.modelHeightRange.size()==result.model.size(),"alternative model range tracks model points");
    require(result.appliedTension==0,"accurately supported conical mound retains its summit prior");
    auto pointedOptions=coarseOnly;pointedOptions.topMode=CompletionTopMode::Pointed;
    auto flatOptions=coarseOnly;flatOptions.topMode=CompletionTopMode::Flat;
    auto pointed=completePile(input,roi,nullptr,pointedOptions),capped=completePile(input,roi,nullptr,flatOptions);
    require(pointed.valid&&capped.valid&&pointed.flatTopHeight==0&&capped.flatTopHeight>0,"explicit modes select uncapped or capped hypotheses instead of silently auto-selecting");
    double pointedTop=0,cappedTop=0;
    for(const auto* group:{&pointed.local,&pointed.model})for(const auto& p:*group)if(std::hypot(p.x,p.y)<1)pointedTop=std::max(pointedTop,double(p.z));
    for(const auto* group:{&capped.local,&capped.model})for(const auto& p:*group){require(p.z<=capped.flatTopHeight+1e-5,"flat mode caps every coarse estimate");if(std::hypot(p.x,p.y)<1)cappedTop=std::max(cappedTop,double(p.z));}
    require(pointedTop>9&&pointedTop>cappedTop+1,"uncapped mode preserves a missing conical summit while flat mode limits its height");
    auto invalidMode=coarseOnly;invalidMode.topMode=static_cast<CompletionTopMode>(99);
    require(!completePile(input,roi,nullptr,invalidMode).valid,"invalid top modes cannot silently select a model");

    // Isolate tension/section regressions from the optional material-prior selection.
    coarseOnly.repose=false;
    auto faceted=input;
    for(auto& p:faceted)if(p.z>.1)p.z=float(8*std::max(0.,1-std::max(std::abs(double(p.x))/15,std::abs(double(p.y))/12))+.7*std::sin(.4*p.x)*std::cos(.35*p.y));
    auto legacy=coarseOnly;legacy.surfaceTension=0;
    auto curved=completePile(faceted,roi,nullptr,legacy),flatter=completePile(faceted,roi,nullptr,coarseOnly);
    require(curved.valid&&flatter.valid&&flatter.appliedTension>0,"mismatched global shape activates final-surface regularization");
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 計算測試中心區域的離散拉普拉斯平均絕對值。 / Compute mean absolute discrete Laplacian over the central test region.
     * @param[in] f 補償結果。 / Completion result.
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 曲率代理量；僅比較相同格距與點域。 / Curvature proxy for comparisons on equal spacing and domains.
     * @endcond
     */
    auto curvature=[](const CompletionResult& f){
        std::map<std::pair<int,int>,double> z;
        for(const auto* group:{&f.local,&f.model})for(const auto& p:*group)z[{int(std::floor(p.x/.25)),int(std::floor(p.y/.25))}]=p.z;
        double sum=0;size_t count=0;
        for(const auto& e:z)if(std::hypot((e.first.first+.5)*.25,(e.first.second+.5)*.25)<3){double lap=-4*e.second;bool full=true;
            for(auto delta:{std::pair<int,int>{1,0},{-1,0},{0,1},{0,-1}}){auto it=z.find({e.first.first+delta.first,e.first.second+delta.second});if(it==z.end()){full=false;break;}lap+=it->second;}
            if(full){sum+=lap*lap;++count;}
        }
        require(count>100,"curvature comparison covers a contiguous unseen patch");return std::sqrt(sum/count)/(.25*.25);
    };
    require(curvature(flatter)<curvature(curved)*.9,"reduce reconstructed curvature in an unobserved summit patch");
    // A genuinely planar missing side gives an independent height reference.
    // Repeat after a 90-degree XY rotation to catch fixed-axis special cases.
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 比較缺測側面補點與已知平面的 RMSE。 / Compare reconstructed missing-side points with the known plane.
     * @param[in] f 補償結果。 / Completion result.
     * @param[in] rotated 是否反轉測試場景的旋轉。 / Whether to undo the test scene rotation.
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 高度 RMSE（m），支撐不足時測試失敗。 / Height RMSE (m); insufficient support fails the test.
     * @endcond
     */
    auto planarSideError=[](const CompletionResult& f,bool rotated){
        double squared=0;size_t count=0;
        for(const auto* group:{&f.local,&f.model})for(const auto& p:*group){
            double x=rotated?p.y:p.x,y=rotated?-p.x:p.y;
            if(y>4&&y<9&&std::abs(x)<4){double truth=8*(1-y/12);squared+=(p.z-truth)*(p.z-truth);++count;}
        }
        require(count>=600,"missing planar side has enough independent validation cells");return std::sqrt(squared/count);
    };
    auto tensionOnly=coarseOnly;tensionOnly.sectionStraightening=0;
    auto roundedSide=completePile(faceted,roi,nullptr,tensionOnly);
    require(roundedSide.valid&&planarSideError(flatter,false)<.85*planarSideError(roundedSide,false),"section straightening improves a known missing planar side beyond summit tension");
    auto rotatedPoints=faceted;for(auto& p:rotatedPoints){float x=p.x;p.x=-p.y;p.y=x;}
    RoiResult rotatedRoi=roi;rotatedRoi.x0=-roi.y0-roi.height*roi.cellSize;rotatedRoi.y0=roi.x0;
    rotatedRoi.width=roi.height;rotatedRoi.height=roi.width;rotatedRoi.low={-12,-15,0};rotatedRoi.high={12,15,10};
    for(size_t y=0;y<roi.height;++y)for(size_t x=0;x<roi.width;++x)rotatedRoi.mask[x*rotatedRoi.width+roi.height-1-y]=roi.mask[y*roi.width+x];
    auto rotatedRounded=completePile(rotatedPoints,rotatedRoi,nullptr,tensionOnly),rotatedStraight=completePile(rotatedPoints,rotatedRoi,nullptr,coarseOnly);
    require(rotatedRounded.valid&&rotatedStraight.valid&&planarSideError(rotatedStraight,true)<.85*planarSideError(rotatedRounded,true),"section straightening works after XY rotation");
    auto badSection=coarseOnly;badSection.sectionStraightening=1.1;
    require(!completePile(input,roi,nullptr,badSection).valid,"reject invalid section strength");
    auto badTension=coarseOnly;badTension.surfaceTension=-1;require(!completePile(input,roi,nullptr,badTension).valid,"reject invalid flattening strength");
    require(input.size()==original.size(),"completion preserves input count");
    for(size_t i=0;i<input.size();++i)require(input[i].x==original[i].x&&input[i].y==original[i].y&&input[i].z==original[i].z&&input[i].intensity==7,"completion preserves measurements exactly");
    // Ambiguous top hypotheses used to punch a hole in an otherwise closed surface.
    auto ambiguous=scene(false);
    ambiguous.erase(std::remove_if(ambiguous.begin(),ambiguous.end(),
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 以測試指定幾何條件判斷位置或點的成員資格。 / Test point/location membership using the synthetic geometric condition.
     * @param[in] p 輸入點或點雲（m）。 / Input point or point cloud (m).
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 符合此回呼所列幾何條件時為 true。 / True when the callback geometry condition holds.
     * @endcond
     */
    [](const Point& p){return std::sqrt(p.x*p.x/225+p.y*p.y/144)<.55;}),ambiguous.end());
    for(auto& p:ambiguous)if(p.z>.2)p.z+=.3*std::sin(17*p.x)*std::cos(13*p.y);
    auto closedTop=completePile(ambiguous,roiFor(false));
    require(closedTop.valid&&closedTop.enclosedModelCells>0&&closedTop.unknownCells==0,"enclosed model disagreement no longer leaves a summit hole");
    double ambiguousSummit=0;for(const auto& p:closedTop.model)if(std::hypot(p.x,p.y)<.4)ambiguousSummit=std::max(ambiguousSummit,double(p.z));
    require(ambiguousSummit>9&&ambiguousSummit<11,"ambiguous summit uses best fitted surface");
    CompletionOptions shortRange;shortRange.maxExtrapolation=3;
    auto limitedTop=completePile(ambiguous,roiFor(false),nullptr,shortRange);
    require(limitedTop.valid&&limitedTop.unknownCells>0,"hard distance limit remains enforced for enclosed holes");
    for(const auto* group:{&limitedTop.local,&limitedTop.model})for(const auto& p:*group)require(std::hypot(p.x,p.y)>.4,"summit restoration cannot override distance limit");
    QTemporaryDir temporary;require(temporary.isValid(),"integration temporary directory");
    QString fixture=temporary.filePath("partial_mound.ply");
    {std::ofstream out(fixture.toStdString());out<<"ply\nformat ascii 1.0\nelement vertex "<<input.size()<<"\nproperty float x\nproperty float y\nproperty float z\nend_header\n";for(const auto& p:input)out<<p.x<<' '<<p.y<<' '<<p.z<<'\n';}
    RoiOptions pipelineRoi;pipelineRoi.coreRadius=1;WallOptions pipelineWalls;pipelineWalls.enabled=false;
    auto pipelineAll=processCloud(fixture,0,{false,.2,4},true,&pipelineRoi,&pipelineWalls);
    auto pipelineLimited=processCloud(fixture,1,{false,.2,4},true,&pipelineRoi,&pipelineWalls);
    require(pipelineAll.error.isEmpty()&&pipelineAll.completion&&pipelineAll.completion->valid&&pipelineLimited.completion&&pipelineLimited.completion->valid,"full PLY pipeline reaches completion");
    require(pipelineAll.completion->model.size()==pipelineLimited.completion->model.size()&&pipelineAll.completion->local.size()==pipelineLimited.completion->local.size(),"completion independent of display cap");
    require(pipelineLimited.modelFill.size()==1&&pipelineLimited.localFill.size()==1&&pipelineAll.before.size()==input.size(),"completion preview capped without mixing or deleting raw measurements");
    require(pipelineAll.volume&&pipelineAll.volume->valid&&pipelineLimited.volume&&pipelineLimited.volume->valid,"pipeline integrates volume before preview sampling");
    require(std::abs(pipelineAll.volume->volume-pipelineLimited.volume->volume)<1e-10&&pipelineAll.volume->occupiedCells==pipelineLimited.volume->occupiedCells,"volume independent of display cap");
    auto independentVolume=calculateGridVolume(pipelineAll.after,pipelineAll.completion->local,pipelineAll.completion->model);
    require(std::abs(independentVolume.volume-pipelineAll.volume->volume)<1e-10,"pipeline uses full measured ROI plus all completed points");
    CompletionOptions noFill;noFill.enabled=false;
    auto measuredOnly=processCloud(fixture,1,{false,.2,4},true,&pipelineRoi,&pipelineWalls,&noFill);
    require(measuredOnly.volume&&measuredOnly.volume->valid&&measuredOnly.volume->estimatedPoints==0&&std::abs(measuredOnly.volume->volume-measuredOnly.volume->measuredVolume)<1e-10,"disabled completion produces explicit measured-only integral");
    auto noGround=processCloud(fixture,1,{false,.2,4},false,&pipelineRoi,&pipelineWalls,&noFill);
    require(noGround.volume&&!noGround.volume->valid&&!noGround.volume->error.isEmpty(),"no ground cannot report a pile volume");
    auto full=scene(false);auto validation=validatePileCompletion(full,roiFor(false));
    require(validation.error.isEmpty()&&validation.reconstructed>validation.targets*.7&&validation.rmse<.5,"contiguous surface holdout reconstructed with bounded error");
    std::vector<Point> wallPoints;for(int y=-120;y<120;++y)for(int z=2;z<65;++z)wallPoints.push_back({12.05f,y*.1f,z*.1f});
    auto walls=detectAndRemoveWalls(wallPoints);auto constrained=completePile(input,roi,&walls);
    require(walls.wallCount>0&&constrained.valid,"wall-constrained completion available");
    for(const auto* group:{&constrained.local,&constrained.model})for(const auto& p:*group)require(!walls.blocksXY(p.x,p.y,0)&&p.x<12.05,"completion cannot cross finite wall into other component");
    auto withGround=input;withGround.push_back({2.08f,1.12f,0,2});withGround.push_back({2.16f,1.12f,0,2});
    auto vetoed=completePile(withGround,roi);require(vetoed.valid,"ground-veto completion available");
    for(const auto* group:{&vetoed.local,&vetoed.model})for(const auto& p:*group)require(!(int(std::floor(p.x/.25))==8&&int(std::floor(p.y/.25))==4),"observed interior ground cannot be overwritten by mound prior");
    CompletionOptions invalid;invalid.spacing=0;require(!validatePileCompletion(input,roi,nullptr,invalid).error.isEmpty(),"validation rejects invalid spacing safely");
    WallReport gapWall;gapWall.runs={{{12.05,-13,12.05,-4},.1,4},{{12.05,4,12.05,13},.1,4}};
    connectWallEndpoints(gapWall);require(gapWall.inferredCount==1,"synthetic missing wall linked");
    auto gapInput=input;gapInput.erase(std::remove_if(gapInput.begin(),gapInput.end(),
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 以測試指定幾何條件判斷位置或點的成員資格。 / Test point/location membership using the synthetic geometric condition.
     * @param[in] p 輸入點或點雲（m）。 / Input point or point cloud (m).
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 符合此回呼所列幾何條件時為 true。 / True when the callback geometry condition holds.
     * @endcond
     */
    [](const Point& p){return p.x>10&&std::abs(p.y)<5&&p.z>.1;}),gapInput.end());
    auto gapCompletion=completePile(gapInput,roi,&gapWall);require(gapCompletion.valid,"completion with inferred wall available");
    for(const auto* group:{&gapCompletion.local,&gapCompletion.model})for(const auto& p:*group)if(std::abs(p.y)<3)require(p.x<12.05,"inferred wall gap blocks surface completion");
    auto obstacleRoi=roi;obstacleRoi.objects=std::make_shared<ObjectReport>();
    for(int x=-3;x<=3;++x)for(int y=-3;y<=3;++y)obstacleRoi.objects->excluded.insert({x,y});
    auto obstacleCompletion=completePile(input,obstacleRoi);
    require(obstacleCompletion.valid,"completion with excluded obstacle footprint available");
    for(const auto* group:{&obstacleCompletion.local,&obstacleCompletion.model})for(const auto& p:*group)require(!obstacleRoi.objects->blocksXY(p.x,p.y),"orange and cyan completion cannot refill excluded vehicle footprint");
    CompletionOptions tiny;tiny.maxCells=100;require(!completePile(input,roi,nullptr,tiny).valid,"grid resource limit enforced");
    require(!completePile({},roi).valid,"unsupported empty scene rejected");
    // 保留高位環帶、遮住平頂中心；不可用圓錐外推製造更高頂點。 / Withhold a plateau center, retaining its upper rim.
    auto plateau=scene(false);auto plateauRoi=roiFor(false);
    for(auto& p:plateau)p.z=float(std::min(6.,double(p.z)));
    std::vector<Point> plateauVisible;for(const auto& p:plateau)if(std::hypot(p.x,p.y)>=3.)plateauVisible.push_back(p);plateau.swap(plateauVisible);
    auto plateauOriginal=plateau;auto plateauFill=completePile(plateau,plateauRoi);
    require(plateauFill.valid&&plateauFill.flatTopHeight>5.9&&plateauFill.flatTopHeight<6.1,"upper measured rim selects a supported flat-top hypothesis");
    size_t plateauCenter=0;
    for(const auto* group:{&plateauFill.local,&plateauFill.model})for(const auto& p:*group){
        require(p.z<=6.001,"coarse and fine synthetic surfaces respect the measured flat top");
        if(std::hypot(p.x,p.y)<1){++plateauCenter;require(p.z>5.8,"missing central plateau stays level");}
    }
    require(plateauCenter>20&&plateau.size()==plateauOriginal.size(),"reconstruct central plateau without changing input");
    CompletionOptions explicitFlat;explicitFlat.topMode=CompletionTopMode::Flat;
    auto forcedPlateau=completePile(plateau,plateauRoi,nullptr,explicitFlat);
    require(forcedPlateau.valid&&forcedPlateau.flatTopHeight>5.9&&forcedPlateau.flatTopHeight<6.1,"explicit flat mode accepts a genuinely flat upper rim");
    for(const auto* group:{&forcedPlateau.local,&forcedPlateau.model})for(const auto& p:*group)require(p.z<=6.001,"explicit flat mode also caps fine-stage estimates");

    for(size_t i=0;i<plateau.size();++i)require(plateau[i].x==plateauOriginal[i].x&&plateau[i].y==plateauOriginal[i].y&&plateau[i].z==plateauOriginal[i].z&&plateau[i].intensity==plateauOriginal[i].intensity,"flat-top reconstruction preserves measured XYZ and intensity");
    auto flat=input;for(auto& p:flat)p.z=2;require(!completePile(flat,roi).valid,"flat ambiguous scene not forced into mound");
    std::cout<<"Completion: summit="<<centerHeight<<" m; holdout "<<validation.reconstructed<<"/"<<validation.targets<<" cells; RMSE="<<validation.rmse<<" m\n";
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
