/** @file ground_test.cpp
 * @brief 周邊雜物稀釋全域地面支撐的回歸驗證。 / Regressions for globally diluted ground support.
 */
#include "cloud.h"
#include <cmath>
#include <iostream>
#include <random>
#include <stdexcept>

/** @brief 驗證合成條件。 / Assert a synthetic condition.
 * @param[in] ok 必須成立的條件。 / Required condition.
 * @param[in] message 失敗訊息。 / Failure message.
 * @par 輸出 / Output
 * 無回傳值；失敗時拋出 runtime_error。 / No return value; throws runtime_error on failure.
 */
static void require(bool ok,const char* message){if(!ok)throw std::runtime_error(message);}
/** @brief 建立低位地面與大量不共面的上方背景。 / Build low ground and extensive nonplanar upper clutter.
 * @param[in] ground 是否包含真實地面。 / Whether to include true ground.
 * @param[in] angle XY 旋轉角（弧度）。 / XY rotation (radians).
 * @return 公尺制合成量測，intensity 保留來源標記。 / Synthetic measurements (m) with provenance intensity tags.
 */
static std::vector<Point> scene(bool ground,double angle){
    std::vector<Point> points;std::mt19937 rng(31);std::uniform_real_distribution<double> z(8,35);
    for(int x=-35;x<65;++x)for(int y=-35;y<65;++y){
        double height=z(rng);
        for(int j=0;j<8;++j){double px=x+.12+j*.02,py=y+.16+j*.01;
            if(ground&&x>=0&&x<36&&y>=0&&y<36)points.push_back({float(px),float(py),float(.06*px-.03*py-2),9});
            points.push_back({float(px),float(py),float(.06*px-.03*py+height),2});
        }
    }
    for(auto& p:points){double x=p.x,y=p.y;p.x=float(1000+std::cos(angle)*x-std::sin(angle)*y);p.y=float(-700+std::sin(angle)*x+std::cos(angle)*y);}
    return points;
}
/** @brief 執行低支撐地面接受與拒絕條件測試。 / Test low-support ground acceptance and rejection conditions.
 * @par 輸入 / Input
 * 使用有／無地面及旋轉的合成場景。 / Synthetic scenes with/without ground and rotation.
 * @return 0 表示全部通過，1 表示失敗。 / Zero if all checks pass, one on failure.
 */
int main(){try {
    for(double angle:{0.,.63}){
        auto points=scene(true,angle);auto g=estimateGround(points);
        require(g.valid,"ground supported between ten and fifteen percent is accepted");
        require(g.inliers>=30&&g.supportRatio>=.10&&g.supportRatio<.15,"synthetic scene reproduces diluted global support");
        require(g.belowRatio<=.2,"accepted ground respects below-plane rejection");
        normalizeGround(points,g);
        double squared=0;size_t count=0;
        for(const auto& p:points)if(p.intensity==9){squared+=double(p.z)*p.z;++count;}
        require(count>0&&std::sqrt(squared/count)<.02,"accepted plane normalizes known ground near zero");
        auto original=points;bool rejected=false;
        try{normalizeGround(points,GroundPlane{});}catch(const std::runtime_error&){rejected=true;}
        require(rejected&&points.front().x==original.front().x&&points.front().z==original.front().z,"invalid ground cannot silently transform measured points");
    }
    require(!estimateGround(scene(false,0)).valid,"nonplanar clutter alone cannot invent a ground plane");
    std::vector<Point> steep;
    for(int x=0;x<30;++x)for(int y=0;y<30;++y)for(int j=0;j<8;++j){float px=x+.1f+j*.02f,py=y+.2f+j*.01f;steep.push_back({px,py,.5f*px});}
    require(!estimateGround(steep).valid,"local support never bypasses the slope limit");
    std::cout<<"Diluted-ground diagnostics, invalid normalization, unsupported clutter and slope guards passed\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
