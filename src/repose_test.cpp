/**
 * @file repose_test.cpp
 * @brief 合成回歸測試：實測自由側坡角度估計及平頂保護下的柔性側坡上限。 / Measured free-flank angles and soft slope limits with flat-top protection. Test fixtures and assertions.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#include "repose.h"
#include "completion.h"
#include "roi.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>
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
 * @brief 計算合成料面的已知高度，供回歸測試比較。 / Evaluate the known synthetic surface height for regression checks.
 * @param[in] x 查詢 X 座標（m）。 / Query X coordinate (m).
 * @param[in] y 查詢 Y 座標（m）。 / Query Y coordinate (m).
 * @return 合成料面高度（m）。 / Synthetic surface height (m).
 */
static double surface(double x,double y){return std::min(8.,std::max(0.,12-std::tan(35*3.141592653589793/180)*std::hypot(x,y)));}
/**
 * @brief 建立具有可控制缺測或幾何變換的合成點雲。 / Build a synthetic cloud with controlled missing data or geometric transforms.
 * @param[in] partial 是否移除部分頂部或背面量測。 / Whether to omit part of the top or back surface.
 * @param[in] rotation XY 旋轉角（弧度）。 / XY rotation angle (radians).
 * @return 合成測試資料；不讀寫驗證點雲。 / Synthetic test data without reading or writing validation scans.
 */
static std::vector<Point> scene(bool partial,double rotation) {
    std::vector<Point> points;double c=std::cos(rotation),s=std::sin(rotation);
    for(int ix=-84;ix<=84;++ix)for(int iy=-84;iy<=84;++iy)for(double offset:{.06,.16}) {
        double x=ix*.25+offset,y=iy*.25+.12,z=surface(x,y);
        if(partial&&z>.2&&(y>4||std::hypot(x,y)<4))continue;
        points.push_back({float(3+c*x-s*y),float(-4+s*x+c*y),float(z),7});
    }
    return points;
}
/**
 * @brief 建立固定測試範圍的有效 ROI。 / Construct a valid ROI over the fixed test domain.
 * @par 輸入 / Input
 * 無顯式參數；成員函數讀取目前物件狀態。 / No explicit parameters; methods use current object state.
 * @return 合成測試資料；不讀寫驗證點雲。 / Synthetic test data without reading or writing validation scans.
 */
static RoiResult roi(){RoiResult r;r.valid=true;r.x0=-30;r.y0=-30;r.cellSize=.5;r.width=r.height=120;r.mask.assign(14400,1);r.low={-25,-25,0};r.high={25,25,8};return r;}
/**
 * @brief 執行 repose 模組的合成回歸測試，失敗時印出原因。 / Run synthetic regression checks for repose, printing the failure reason.
 * @par 輸入 / Input
 * 無顯式參數；成員函數讀取目前物件狀態。 / No explicit parameters; methods use current object state.
 * @return 0 表示全部斷言通過；1 表示捕捉到測試失敗。 / Zero if all assertions pass; one for a caught test failure.
 */
int main(){try {
    for(double rotation:{0.,.63}) {
        auto points=scene(false,rotation),original=points;auto estimate=estimateReposeAngle(points,roi());
        require(estimate.valid&&estimate.samples>=100&&std::abs(estimate.angle-35)<1,"estimate the flank angle of a broad flat-topped mound after rotation and translation");
        for(size_t i=0;i<points.size();++i)require(points[i].x==original[i].x&&points[i].y==original[i].y&&points[i].z==original[i].z&&points[i].intensity==original[i].intensity,"angle estimation preserves XYZ and intensity");
    }
    constexpr size_t w=65,h=65;constexpr double step=.25;
    for(bool rotate:{false,true}) {
        std::vector<double> z(w*h);std::vector<unsigned char> active(w*h,1),adjustable(w*h,1);
        for(size_t y=0;y<h;++y)for(size_t x=0;x<w;++x){double px=(double(x)-32)*step,py=(double(y)-32)*step;
            if(rotate)std::swap(px,py);
            double radius=std::max(std::abs(px),std::abs(py));
            z[y*w+x]=6-.55*std::max(0.,radius-3)+.5*std::exp(-((px-4.1)*(px-4.1)+py*py)/.12);
            if(x==0||y==0||x+1==w||y+1==h)adjustable[y*w+x]=0;
        }
        auto limited=limitReposeSlopes(z,active,adjustable,w,h,step,35);
        require(limited.valid&&limited.constrainedCells>0&&limited.preservedTopCells>100,"activate a soft slope bound while identifying a broad flat top");
        require(limited.excessAfter<.8*limited.excessBefore,"reduce steep-flank excess without inventing a ridge");
        const double oldPeak=*std::max_element(z.begin(),z.end());
        for(size_t y=0;y<h;++y)for(size_t x=0;x<w;++x){size_t i=y*w+x;
            require(std::isfinite(limited.heights[i])&&limited.heights[i]>=0&&limited.heights[i]<=oldPeak+1e-9,"bounded finite estimates cannot raise the old peak");
            if(!adjustable[i]||(std::abs(int(x)-32)<=8&&std::abs(int(y)-32)<=8))require(limited.heights[i]==z[i],"preserve measured cells and the full flat-top area exactly");
        }
        auto blocked=active;std::fill(blocked.begin(),blocked.end(),0);
        auto skipped=limitReposeSlopes(z,blocked,adjustable,w,h,step,35);
        require(skipped.valid&&skipped.heights==z,"inactive wall or unsupported domains do not authorize slope changes");
    }
    auto partial=scene(true,0),original=partial;CompletionOptions options;
    options.smallGaps=options.largeGaps=options.wallSeams=false;options.repose=false;
    auto flat=completePile(partial,roi(),nullptr,options);options.repose=true;options.reposeAngle=35;
    auto combined=completePile(partial,roi(),nullptr,options);
    require(flat.valid&&combined.valid&&combined.reposeApplied&&combined.reposeAngle==35,"run flattening and a manual slope bound together");
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 將局部與模型補點整理成 XY 高度對照表。 / Convert local/model estimates into an XY height lookup.
     * @param[in] c 補償結果。 / Completion result.
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return XY→高度對照表（m）。 / XY-to-height lookup (m).
     * @endcond
     */
    auto grid=[](const CompletionResult& c){std::map<std::pair<float,float>,float> out;for(const auto* group:{&c.local,&c.model})for(const auto& p:*group)out[{p.x,p.y}]=p.z;return out;};
    auto a=grid(flat),b=grid(combined);require(a.size()==b.size(),"angle regularization keeps the original completion coverage");
    double peakA=0,peakB=0;for(const auto& e:a){require(b.count(e.first),"angle regularization never adds a new footprint");peakA=std::max(peakA,double(e.second));peakB=std::max(peakB,double(b.at(e.first)));}
    require(peakB<=peakA+.001,"combined completion does not restore a raised crest");
    require(combined.fitMedianError==flat.fitMedianError&&combined.modelName==flat.modelName,"angle calibration does not replace the original shape fit with a ridge");
    for(size_t i=0;i<partial.size();++i)require(partial[i].x==original[i].x&&partial[i].y==original[i].y&&partial[i].z==original[i].z&&partial[i].intensity==original[i].intensity,"completion preserves source measurements");
    auto horizontal=scene(false,0);for(auto& p:horizontal)p.z=1;
    require(!estimateReposeAngle(horizontal,roi()).valid,"flat terrain alone cannot authorize an angle estimate");
    std::vector<Point> narrow;for(int i=0;i<200;++i)narrow.push_back({i*.1f,0,i*.05f});
    require(!estimateReposeAngle(narrow,roi()).valid,"one scanline cannot authorize an angle estimate");
    options.reposeAngle=70;require(!completePile(partial,roi(),nullptr,options).valid,"invalid angle overrides are rejected");
    std::cout<<"Measured repose, flat-top preservation, soft slopes, rotation, coverage and fallbacks passed\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
