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
/** @brief 建立多數平坦地面及會污染低分位數的少數下方雜層。 / Build majority ground with minority sub-ground contamination.
 * @param[in] angle XY 旋轉角（弧度）。 / XY rotation (radians).
 * @return 實測標記 9 為真地面、2 為下方雜層的合成點。 / Synthetic points tagged 9 for ground and 2 for lower contamination.
 */
static std::vector<Point> contaminated(double angle) {
    std::vector<Point> points;std::mt19937 rng(81);std::uniform_real_distribution<double> depth(.3,3.);
    for(int x=0;x<60;++x)for(int y=0;y<60;++y){double d=(x%8==0)?3.:depth(rng);
        for(int j=0;j<12;++j){double px=x+.1+j*.025,py=y+.12+j*.015;
            points.push_back({float(px),float(py),float(.08*px-.03*py-1),9});
            if(j<3)points.push_back({float(px+.03),float(py),float(.08*(px+.03)-.03*py-1-d),2});
        }
    }
    for(auto& p:points){double x=p.x,y=p.y;p.x=float(1000+std::cos(angle)*x-std::sin(angle)*y);p.y=float(-700+std::sin(angle)*x+std::cos(angle)*y);}
    return points;
}
/** @brief 建立低位扣分偏好少數下層的場景，主地面代表點仍較多。 / Build a scene where below-plane penalties favor a minority lower layer.
 * @param[in] angle XY 旋轉（弧度）。 / XY rotation (radians).
 * @return 地面標記 9、下層標記 2，另有非平面背景。 / Ground tagged 9, lower layer tagged 2, plus nonplanar clutter.
 */
static std::vector<Point> scoringBias(double angle) {
    std::vector<Point> points;std::mt19937 rng(62);std::uniform_real_distribution<double> upper(8,35);
    for(int x=0;x<100;++x)for(int y=0;y<100;++y){double background=upper(rng);
        for(int j=0;j<12;++j){double px=x+.1+j*.02,py=y+.15+j*.013,z=.03*px-.02*py-1;
            if(x<34){points.push_back({float(px),float(py),float(z),9});
                if(x%3==0&&j<3)points.push_back({float(px+.01),float(py),float(z-.4),2});}
            if(j<8)points.push_back({float(px),float(py),float(z+background),3});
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
    for(double angle:{0.,.63}) {
        auto points=contaminated(angle),original=points;auto g=estimateGround(points);
        require(g.valid&&g.dominantLayer&&g.supportRatio>=.5,"majority layer replaces a weak plane biased downward by low quantiles");
        normalizeGround(points,g);double squared=0;size_t count=0;
        for(size_t i=0;i<points.size();++i){require(points[i].intensity==original[i].intensity,"normalization preserves contamination provenance");
            if(points[i].intensity==9){squared+=double(points[i].z)*points[i].z;++count;}}
        require(count>0&&std::sqrt(squared/count)<.03,"dominant measured ground is normalized near zero");
    }
    bool rescued=false;
    for(double angle:{0.,.63}) {
        auto points=scoringBias(angle);auto g=estimateGround(points);
        require(g.valid&&g.supportRatio>=.2&&g.belowRatio<=.2,"support-first rescue retains the global below-plane safety limit");
        rescued|=g.supportRefined;normalizeGround(points,g);double squared=0;size_t count=0;
        for(const auto& p:points)if(p.intensity==9){squared+=double(p.z)*p.z;++count;}
        require(count&&std::sqrt(squared/count)<.03,"a minority lower layer cannot depress the majority observed floor");
    }
    require(rescued,"the minority-layer fixture exercises weak-fit support rescue in at least one orientation");
    require(!estimateGround(scene(false,0)).valid,"nonplanar clutter alone cannot invent a ground plane");
    std::vector<Point> steep;
    for(int x=0;x<30;++x)for(int y=0;y<30;++y)for(int j=0;j<8;++j){float px=x+.1f+j*.02f,py=y+.2f+j*.01f;steep.push_back({px,py,.5f*px});}
    require(!estimateGround(steep).valid,"local support never bypasses the slope limit");
    std::cout<<"Diluted-ground diagnostics, invalid normalization, unsupported clutter and slope guards passed\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
