/**
 * @file wall_links_test.cpp
 * @brief 合成回歸測試：有幾何及料堆支撐的有限牆端點補接。 / Finite wall-endpoint linking with geometric and pile support. Test fixtures and assertions.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#include "walls.h"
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
    std::cout<<"Endpoint gap continuation, conservative U closure, provenance and barriers passed\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
