/**
 * @file completion.cpp
 * @brief 形狀先驗、缺測料面求解、平直化與補洞串接。 / Shape priors, missing-surface solving, flattening and gap-fill orchestration.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#include "completion.h"
#include "completion_tiles.h"
#include "small_gaps.h"
#include "sparse_constraints.h"
#include "large_gaps.h"
#include "wall_seams.h"
#include "roi.h"
#include "objects.h"
#include "object_completion.h"
#include "walls.h"
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <Eigen/IterativeLinearSolvers>
#include <algorithm>
#include <cmath>
#include <map>
#include <queue>
#include <numeric>

namespace {
using Key=std::pair<long long,long long>;
/** @brief 格網局部量測、支點或統計暫存；欄位用途依本模組定義。 / Module-local cell measurements, anchors or statistics. */
struct Cell {std::vector<float> z;double x=0,y=0;};
/** @brief 凍結的實測或補償曲面支點（m）。 / Frozen measured or estimated surface anchor (m). */
struct Anchor {double x,y,z;};
/**
 * @brief 以 nth_element 取得次序統計量，不修改呼叫端資料。 / Obtain an order statistic using nth_element without modifying caller data.
 * @param[in] values 數值副本，允許在函數內重排。 / Value copy, reordered internally.
 * @param[in] q 分位比例（0～1）；呼叫端須保證範圍有效。 / Quantile fraction (0–1); caller must provide a valid range.
 * @return 指定次序的值；空集合回傳 0。 / Requested order statistic; zero for empty input.
 */
double quantile(std::vector<double> values,double q) {
    if(values.empty())return 0;
    size_t i=size_t(q*(values.size()-1));std::nth_element(values.begin(),values.begin()+i,values.end());return values[i];
}
/**
 * @brief 以 ROI 內各格高度 P80 與平均 XY 建立料面支點。 / Build surface anchors using per-cell P80 height and mean XY inside ROI.
 * @param[in] points 完整來源點雲（m），保留供幾何限制，不受預覽抽樣影響。 / Full source cloud (m), retained for geometric constraints and independent of preview sampling.
 * @param[in] roi 地面歸零座標中的有效料堆 ROI。 / Valid pile ROI in the ground-normalized frame.
 * @param[in] step 支點 XY 格距（m）。 / Anchor XY grid spacing (m).
 * @return 有足夠量測支撐的支點（m）。 / Sufficiently supported anchors (m).
 */
std::vector<Anchor> anchorsFor(const std::vector<Point>& points,const RoiResult& roi,double step) {
    std::map<Key,Cell> cells;
    for(const auto& p:points)if(std::isfinite(p.x)&&std::isfinite(p.y)&&std::isfinite(p.z)&&p.z>.2&&roi.contains(p)) {
        auto& c=cells[{static_cast<long long>(std::floor(p.x/step)),static_cast<long long>(std::floor(p.y/step))}];
        c.z.push_back(p.z);c.x+=p.x;c.y+=p.y;
    }
    std::vector<Anchor> anchors;
    for(auto& e:cells){auto& c=e.second;if(c.z.size()<2)continue;size_t k=(c.z.size()-1)*4/5;std::nth_element(c.z.begin(),c.z.begin()+k,c.z.end());anchors.push_back({c.x/c.z.size(),c.y/c.z.size(),c.z[k]});}
    return anchors;
}
/** @brief 橢圓料堆形狀參數與擬合損失；不是脊線假設。 / Elliptical mound parameters and fitting loss, without a ridge assumption. */
struct Shape {
    Eigen::Matrix<double,6,1> p; // center x/y, log radii, angle, log height.
    int type=0;
    double loss=1e300;
    double ceiling=1e300; // 實測高位支撐的水平頂；未啟用時不截頂。 / Supported horizontal top, otherwise uncapped.
    /**
     * @brief 依形狀參數計算指定 XY 的先驗高度，橢圓域外為 0。 / Evaluate prior height from shape parameters, returning zero outside the ellipse.
     * @param[in] x 查詢 X 座標（m）。 / Query X coordinate (m).
     * @param[in] y 查詢 Y 座標（m）。 / Query Y coordinate (m).
     * @return 形狀先驗離地高度（m）。 / Shape-prior height above ground (m).
     */
    double height(double x,double y) const {
        double c=std::cos(p[4]),s=std::sin(p[4]),dx=x-p[0],dy=y-p[1];
        double u=(c*dx+s*dy)/std::exp(p[2]),v=(-s*dx+c*dy)/std::exp(p[3]);
        double r2=u*u+v*v;
        if(r2>=1)return 0;
        double h=type==0?1-std::sqrt(r2):type==1?std::sqrt(1-r2):1-r2;
        return std::min(ceiling,std::exp(p[5])*h);
    }
};
/** @brief 可接受形狀假說、頂高敏感度與穩健誤差。 / Accepted shape hypotheses, peak sensitivity and robust error. */
struct Fit {std::vector<Shape> alternatives;double median=0,lo=0,hi=0;QString error;};
/**
 * @brief 以穩健損失擬合多個料堆形狀，檢查高度、寬度與方位支撐。 / Robustly fit mound alternatives and validate height, extent and angular support.
 * @param[in] all 實測料面支點（m），內部限制擬合樣本數。 / Measured surface anchors (m), internally capped for fitting.
 * @param[in] mode 允許的頂部形狀候選。 / Permitted top-shape candidates.
 * @return 可用形狀、擬合誤差與頂高敏感度；不適用時附 error。 / Accepted shapes, fit error and peak sensitivity; error if unsupported.
 */
Fit fitShapes(const std::vector<Anchor>& all,CompletionTopMode mode) {
    Fit result;
    if(all.size()<100){result.error="有效料面支點不足 100 格，暫不補償";return result;}
    std::vector<Anchor> data;
    size_t n=std::min<size_t>(4000,all.size());for(size_t i=0;i<n;++i)data.push_back(all[i*all.size()/n]);
    std::vector<double> zs;Eigen::Vector2d mean=Eigen::Vector2d::Zero(),highCenter=Eigen::Vector2d::Zero();double weight=0;
    double xmin=1e300,ymin=1e300,xmax=-1e300,ymax=-1e300;
    for(const auto& a:data){zs.push_back(a.z);mean+=Eigen::Vector2d(a.x,a.y);double w=a.z*a.z;highCenter+=w*Eigen::Vector2d(a.x,a.y);weight+=w;xmin=std::min(xmin,a.x);xmax=std::max(xmax,a.x);ymin=std::min(ymin,a.y);ymax=std::max(ymax,a.y);}
    mean/=data.size();highCenter/=std::max(weight,1e-9);
    double z95=quantile(zs,.95),sx=xmax-xmin,sy=ymax-ymin,span=std::max(sx,sy);
    if(std::min(sx,sy)<3||z95<.7||z95-quantile(zs,.1)<std::max(.5,z95*.15)){result.error="料面高度或平面範圍不足，暫不推估";return result;}
    Eigen::Matrix2d cov=Eigen::Matrix2d::Zero();for(const auto& a:data){auto d=(Eigen::Vector2d(a.x,a.y)-mean).eval();cov+=d*d.transpose();}cov/=data.size();
    Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> eig(cov);
    if(eig.eigenvalues()[0]<1){result.error="料面支撐過窄，無法推估背面";return result;}
    double angle=std::atan2(eig.eigenvectors()(1,1),eig.eigenvectors()(0,1));
    double radius0=0,radius1=0;for(const auto& a:data){double dx=a.x-highCenter.x(),dy=a.y-highCenter.y();radius0=std::max(radius0,std::abs(std::cos(angle)*dx+std::sin(angle)*dy));radius1=std::max(radius1,std::abs(-std::sin(angle)*dx+std::cos(angle)*dy));}
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 將形狀中心、尺度及頂高限制在擬合搜尋範圍。 / Clamp shape center, scale and peak to fitting bounds.
     * @param[in,out] m 候選形狀；非 const 參照會原地限制參數。 / Candidate shape; a non-const reference is clamped in place.
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @par 輸出與副作用 / Output and effects
     * 無回傳值；依上述功能更新捕獲的容器、狀態或繪圖輸出。 / No return value; updates captured containers, state or rendering as described above.
     * @endcond
     */
    auto clamp=[&](Shape& m){m.p[0]=std::clamp(m.p[0],xmin-.25*span,xmax+.25*span);m.p[1]=std::clamp(m.p[1],ymin-.25*span,ymax+.25*span);for(int a=2;a<4;++a)m.p[a]=std::clamp(m.p[a],std::log(span*.15),std::log(span*1.5));m.p[5]=std::clamp(m.p[5],std::log(z95*.8),std::log(z95*2.5));};
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 計算候選形狀對實測支點的平均 Huber 損失。 / Evaluate mean Huber loss against observed anchors.
     * @param[in] m 候選形狀；非 const 參照會原地限制參數。 / Candidate shape; a non-const reference is clamped in place.
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 平均穩健損失。 / Mean robust loss.
     * @endcond
     */
    auto cost=[&](const Shape& m){double sum=0;for(const auto& a:data){double r=std::abs(m.height(a.x,a.y)-a.z);sum+=r<=.75?.5*r*r:.75*(r-.375);}return sum/data.size();};
    std::vector<Shape> models;
    const int first=mode==CompletionTopMode::Flat?1:0,last=mode==CompletionTopMode::Pointed?1:2;
    for(int variant=first;variant<last;++variant)for(int type=0;type<3;++type)for(int start=0;start<3;++start) {
        Shape m;m.type=type;if(variant)m.ceiling=quantile(zs,.99);Eigen::Vector2d center=start==0?highCenter:start==1?mean:(highCenter+mean)*.5;
        m.p<<center.x(),center.y(),std::log(std::max(2.,radius0*1.15)),std::log(std::max(2.,radius1*1.15)),angle,std::log(z95*(type==0?1.5:1.15));clamp(m);m.loss=cost(m);
        Eigen::Matrix<double,6,1> step;step<<span*.06,span*.06,.13,.13,.12,.13;
        for(int iteration=0;iteration<70;++iteration) {
            bool improved=false;
            for(int a=0;a<6;++a)for(int sign:{-1,1}){Shape candidate=m;candidate.p[a]+=sign*step[a];clamp(candidate);candidate.loss=cost(candidate);if(candidate.loss+1e-9<m.loss){m=candidate;improved=true;}}
            if(!improved){step*=.55;if(step[0]<.025)break;}
        }
        // 同時精修中心、尺度與頂高，避免逐軸搜尋卡在互相補償的參數組。
        // Joint damped Gauss-Newton refinement resolves correlated radii/height parameters.
        double damping=1e-3;
        for(int iteration=0;iteration<45;++iteration) {
            Eigen::Matrix<double,6,6> normal=Eigen::Matrix<double,6,6>::Zero();
            Eigen::Matrix<double,6,1> gradient=Eigen::Matrix<double,6,1>::Zero();
            for(const auto& a:data) {
                double predicted=m.height(a.x,a.y),r=predicted-a.z,weight=std::abs(r)>.75?.75/std::abs(r):1;
                Eigen::Matrix<double,6,1> jac;
                for(int k=0;k<6;++k){double epsilon=k<2?span*1e-5:1e-5;Shape perturbed=m;perturbed.p[k]+=epsilon;jac[k]=(perturbed.height(a.x,a.y)-predicted)/epsilon;}
                normal+=weight*jac*jac.transpose();gradient+=weight*jac*r;
            }
            for(int k=0;k<6;++k)normal(k,k)+=damping*std::max(1.,normal(k,k));
            Eigen::Matrix<double,6,1> delta=normal.ldlt().solve(-gradient);
            if(!delta.allFinite())break;
            for(int k=0;k<6;++k)delta[k]=std::clamp(delta[k],k<2?-span*.1:-.2,k<2?span*.1:.2);
            Shape candidate=m;candidate.p+=delta;clamp(candidate);candidate.loss=cost(candidate);
            if(candidate.loss<m.loss){m=candidate;damping=std::max(1e-8,damping*.4);if(delta.norm()<1e-5)break;}
            else {damping*=5;if(damping>1e8)break;}
        }
        models.push_back(m);
    }
    std::sort(models.begin(),models.end(),
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 依擬合損失由小到大排序形狀。 / Order shapes by increasing fit loss.
     * @param[in] a 比較或判斷用的輸入值，型別見函數簽章。 / Input value for comparison or membership; see signature for type.
     * @param[in] b 比較或判斷用的輸入值，型別見函數簽章。 / Input value for comparison or membership; see signature for type.
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 第一形狀損失較小時為 true。 / True if the first shape has lower loss.
     * @endcond
     */
    [](const Shape& a,const Shape& b){return a.loss<b.loss;});
    const auto& best=models.front();std::vector<double> errors;for(const auto& a:data)errors.push_back(std::abs(best.height(a.x,a.y)-a.z));result.median=quantile(errors,.5);
    if(result.median>std::max(.65,z95*.12)){result.error=QString("整體形狀與量測不合（中位誤差 %1 m），暫不外推").arg(result.median,0,'f',2);return result;}
    bool occupied[12]{};size_t coverage=0;
    for(const auto& a:data)if(a.z>z95*.25){double phi=std::atan2(a.y-best.p[1],a.x-best.p[0]);int bin=std::clamp(int((phi+3.141592653589793)*12/(2*3.141592653589793)),0,11);occupied[bin]=true;}
    for(bool b:occupied)coverage+=b;
    if(coverage<5){result.error="可見側坡方位不足，背面形狀無法辨識";return result;}
    for(const auto& m:models)if(m.loss<=best.loss*1.25+.0025)result.alternatives.push_back(m);
    // 保留各種同樣能解釋量測的形狀；模型差異是敏感度，不是機率信賴區間。
    // Comparable fits provide shape sensitivity, never statistical confidence.
    result.lo=1e300;result.hi=0;
    for(const auto& m:result.alternatives){result.lo=std::min(result.lo,std::min(m.ceiling,std::exp(m.p[5])));result.hi=std::max(result.hi,std::min(m.ceiling,std::exp(m.p[5])));}
    return result;
}
}

QString completionTopModeName(CompletionTopMode mode) {
    switch(mode) {
    case CompletionTopMode::Automatic:return "自動";
    case CompletionTopMode::Pointed:return "尖頂（不截頂）";
    case CompletionTopMode::Flat:return "平頂（實測高度截頂）";
    }
    return "未知模式";
}

/**
 * @cond IMPLEMENTATION_NOTES
 * @brief 擬合料面先驗並求解缺測高度，依序平直化、限制側坡及補洞。 / Fit surface priors and solve missing heights, then flatten, limit flanks and fill gaps.
 * @param[in] points 完整來源點雲（m），保留供幾何限制，不受預覽抽樣影響。 / Full source cloud (m), retained for geometric constraints and independent of preview sampling.
 * @param[in] roi 地面歸零座標中的有效料堆 ROI。 / Valid pile ROI in the ground-normalized frame.
 * @param[in] walls 有限牆面報告；指標為 nullptr 時不使用牆限制。 / Finite-wall report; a null pointer disables wall constraints.
 * @param[in] o 此階段設定；長度為公尺，角度另註。 / Stage options; lengths in meters unless otherwise specified.
 * @return 局部／模型補點、敏感度範圍與報告；失敗時 valid=false，實測點不變。 / Local/model estimates, sensitivity ranges and reports; invalid on failure, observations unchanged.
 * @endcond
 */
CompletionResult completePile(const std::vector<Point>& points,const RoiResult& roi,const WallReport* walls,const CompletionOptions& o) {
    CompletionResult result;
    if(!o.enabled){result.error="補償已停用";return result;}
    if(o.topMode!=CompletionTopMode::Automatic&&o.topMode!=CompletionTopMode::Pointed&&o.topMode!=CompletionTopMode::Flat){result.error="無效補償頂部模式";return result;}
    if(!roi.valid){result.error="補償需要有效料堆 ROI";return result;}
    if(!std::isfinite(o.spacing)||o.spacing<.15||o.spacing>1||!std::isfinite(o.maxExtrapolation)||o.maxExtrapolation<1||o.maxExtrapolation>40||!std::isfinite(o.surfaceTension)||o.surfaceTension<0||o.surfaceTension>2||!std::isfinite(o.sectionStraightening)||o.sectionStraightening<0||o.sectionStraightening>1||!std::isfinite(o.reposeAngle)||o.reposeAngle<0||(o.reposeAngle>0&&o.reposeAngle<5)||o.reposeAngle>65||o.maxCells<100||o.maxCells>1000000){result.error="無效補償參數";return result;}
    for(const auto& p:points)if(!std::isfinite(p.x)||!std::isfinite(p.y)||!std::isfinite(p.z)||std::abs(double(p.x))>1e10||std::abs(double(p.y))>1e10){result.error="補償座標無效";return result;}
    auto anchors=anchorsFor(points,roi,o.spacing);result.anchors=anchors.size();auto fit=fitShapes(anchors,o.topMode);result.fitMedianError=fit.median;
    if(fit.alternatives.empty()){result.error=fit.error;return result;}
    if(o.repose&&(o.reposeAngle>0||fit.median>.5*o.spacing)) {
        result.measuredRepose=estimateReposeAngle(points,roi,walls);
        double angle=o.reposeAngle>0?o.reposeAngle:result.measuredRepose.angle;
        if(o.reposeAngle>0||result.measuredRepose.valid) {
            result.reposeApplied=true;result.reposeAngle=angle;
        }else result.reposeNote=result.measuredRepose.error;
    }else result.reposeNote=o.repose?"解析形狀已與量測高度一致，保留原先驗":"安息角側坡上限已停用";
    result.fitMedianError=fit.median;
    const Shape& best=fit.alternatives.front();result.peakLow=fit.lo;result.peakHigh=fit.hi;
    // A well-supported analytic mound keeps its inferred summit. When the
    // global shape fits poorly, add tension on final heights rather than only
    // smoothing residuals around a potentially inflated prior.
    result.appliedTension=o.surfaceTension*std::clamp((fit.median-.5*o.spacing)/(2*o.spacing),0.,1.);
    result.modelName=best.type==0?"橢圓錐":best.type==1?"橢圓圓頂":"橢圓拋物面";
    if(best.ceiling<1e299){result.modelName+="（實測高位平頂）";result.flatTopHeight=best.ceiling;}
    double a=std::exp(best.p[2]),b=std::exp(best.p[3]),c=std::cos(best.p[4]),s=std::sin(best.p[4]);
    double rx=std::hypot(a*c,b*s),ry=std::hypot(a*s,b*c),step=o.spacing;
    double xmin=std::max(best.p[0]-rx,double(roi.low.x)-o.maxExtrapolation),xmax=std::min(best.p[0]+rx,double(roi.high.x)+o.maxExtrapolation);
    double ymin=std::max(best.p[1]-ry,double(roi.low.y)-o.maxExtrapolation),ymax=std::min(best.p[1]+ry,double(roi.high.y)+o.maxExtrapolation);
    double x0=std::floor(xmin/step)*step-step,y0=std::floor(ymin/step)*step-step;
    double wf=std::ceil((xmax-x0)/step)+2,hf=std::ceil((ymax-y0)/step)+2;
    // 矩形配置另設硬上限；有效料面預算在屏障與連通域選擇後檢查。
    // Cap rectangular allocation separately; check the surface budget after barriers and component selection.
    if(!std::isfinite(wf)||!std::isfinite(hf)||wf<3||hf<3||wf*hf>1000000){result.error="補償格網超出資源上限，未產生補點";return result;}
    size_t w=size_t(wf),h=size_t(hf),n=w*h;result.allocatedCells=n;
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 將 XY 轉為列優先格網索引。 / Map XY to a row-major grid index.
     * @param[in] x X 座標（m）。 / X coordinate (m).
     * @param[in] y Y 座標（m）。 / Y coordinate (m).
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 格網索引；有邊界檢查的版本在域外回傳 -1。 / Grid index; checked variants return -1 outside the grid.
     * @endcond
     */
    auto index=[&](double x,double y)->int{double ix=std::floor((x-x0)/step),iy=std::floor((y-y0)/step);if(ix<0||iy<0||ix>=double(w)||iy>=double(h))return -1;return int(size_t(iy)*w+size_t(ix));};
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 將格網索引轉為格中心 XY。 / Convert a grid index to its center XY.
     * @param[in] i 有效格網或連通群索引。 / Valid grid or component index.
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 格中心座標（m）。 / Cell-center coordinates (m).
     * @endcond
     */
    auto position=[&](size_t i){return Eigen::Vector2d(x0+(i%w+.5)*step,y0+(i/w+.5)*step);};
    Eigen::Vector2d supportCenter=Eigen::Vector2d::Zero();double totalWeight=0;
    for(const auto& anchor:anchors){double weight=anchor.z*anchor.z;supportCenter+=weight*Eigen::Vector2d(anchor.x,anchor.y);totalWeight+=weight;}
    supportCenter/=std::max(totalWeight,1e-9);
    std::vector<Cell> cells(n);
    for(const auto& p:points){int i=index(p.x,p.y);if(i>=0)cells[size_t(i)].z.push_back(p.z);}
    std::vector<double> observed(n,NAN),prior(n),residual(n),distance(n,1e300);
    std::vector<unsigned char> active(n),seen(n),wall(n);
    for(size_t i=0;i<n;++i) {
        auto xy=position(i);prior[i]=best.height(xy.x(),xy.y());
        if(roi.excludesNeighbor(xy.x(),xy.y())||(roi.objects&&roi.objects->blocksXY(xy.x(),xy.y()))){wall[i]=1;continue;}
        auto& zs=cells[i].z;
        if(!zs.empty()){size_t k=(zs.size()-1)*4/5;std::nth_element(zs.begin(),zs.begin()+k,zs.end());observed[i]=zs[k];}
        Point surface{float(xy.x()),float(xy.y()),float(std::isfinite(observed[i])?observed[i]:prior[i])};
        if(walls&&walls->blocksSurface(supportCenter.x(),supportCenter.y(),surface)){wall[i]=1;continue;}
        // 已量到的自由地面是空料證據，不讓形狀模型覆蓋；靠牆只限制穿牆。
        // Observed free ground vetoes inferred material; wall boundaries never force height zero.
        bool freeGround=!zs.empty()&&observed[i]<.25;
        bool inconsistent=!zs.empty()&&!roi.contains(surface)&&std::abs(observed[i]-prior[i])>std::max(2.,result.peakHigh*.2);
        active[i]=prior[i]>=.15&&!freeGround&&!inconsistent;
    }
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 取得四連通格網鄰居。 / Get four-connected grid neighbors.
     * @param[in] i 有效格網或連通群索引。 / Valid grid or component index.
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 四個索引，越界鄰居為 -1。 / Four indices with -1 for missing neighbors.
     * @endcond
     */
    auto neighbors=[&](size_t i){return std::array<int,4>{i%w?int(i)-1:-1,i%w+1<w?int(i)+1:-1,i>=w?int(i-w):-1,i+w<n?int(i+w):-1};};
    // 保留包含最多實測 ROI 支點的連通域，禁止補點穿過有限牆片或已知空地。
    // Select the component with most ROI anchors; walls and measured empty ground remain barriers.
    std::vector<size_t> selected,queue;size_t bestSupport=0;
    for(size_t start=0;start<n;++start)if(active[start]&&!seen[start]) {
        queue.clear();queue.push_back(start);seen[start]=1;size_t support=0;
        for(size_t k=0;k<queue.size();++k){size_t i=queue[k];auto xy=position(i);support+=std::isfinite(observed[i])&&roi.contains(Point{float(xy.x()),float(xy.y()),float(observed[i])});for(int j:neighbors(i))if(j>=0&&active[size_t(j)]&&!seen[size_t(j)]){seen[size_t(j)]=1;queue.push_back(size_t(j));}}
        if(support>bestSupport){bestSupport=support;selected=queue;}
    }
    result.activeCells=selected.size();
    if(selected.size()>o.maxCells){result.error="補償有效域超出資源上限，未產生補點";return result;}
    if(bestSupport<50){result.error="重建占地缺乏連續實測支撐";return result;}
    active.assign(n,0);for(size_t i:selected)active[i]=1;
    std::queue<size_t> pending;
    for(size_t i:selected)if(std::isfinite(observed[i])){distance[i]=0;pending.push(i);residual[i]=observed[i]-prior[i];}
    while(!pending.empty()){size_t i=pending.front();pending.pop();for(int j:neighbors(i))if(j>=0&&active[size_t(j)]&&distance[size_t(j)]>distance[i]+step){distance[size_t(j)]=distance[i]+step;pending.push(size_t(j));}}
    // Separate uncertain model heights from hard distance/domain limits. Only
    // enclosed uncertainty holes may be restored; exterior gaps remain unknown.
    std::vector<unsigned char> rejected(n),visited(n);
    for(size_t i:selected)if(!std::isfinite(observed[i])) {
        double low=1e300,high=0;auto xy=position(i);for(const auto& m:fit.alternatives){double z=m.height(xy.x(),xy.y());low=std::min(low,z);high=std::max(high,z);}
        if(distance[i]>o.maxExtrapolation)rejected[i]=1;
        else if(distance[i]>3&&high-low>std::max(1.5,result.peakHigh*.25))rejected[i]=2;
    }
    for(size_t start:selected)if(rejected[start]==2&&!visited[start]) {
        queue.clear();queue.push_back(start);visited[start]=1;bool enclosed=true;
        for(size_t k=0;k<queue.size();++k)for(int j:neighbors(queue[k])) {
            if(j<0||!active[size_t(j)]||rejected[size_t(j)]==1){enclosed=false;continue;}
            if(rejected[size_t(j)]==2&&!visited[size_t(j)]){visited[size_t(j)]=1;queue.push_back(size_t(j));}
        }
        if(enclosed)for(size_t i:queue){rejected[i]=0;++result.enclosedModelCells;}
    }
    std::vector<int> unknown(n,-1);size_t unknownCount=0;
    for(size_t i:selected)if(!std::isfinite(observed[i])) {
        if(rejected[i]){active[i]=0;++result.unknownCells;}
        else unknown[i]=int(unknownCount++);
    }
    if(unknownCount>0) {
        std::vector<Eigen::Triplet<double>> triples;triples.reserve(unknownCount*28);
        Eigen::VectorXd rhs=Eigen::VectorXd::Zero(Eigen::Index(unknownCount));
        /**
         * @cond LOCAL_CALLBACKS
         * @brief 將加權殘差限制累積至稀疏正規方程。 / Accumulate a weighted residual constraint into sparse normal equations.
         * @param[in] coeff 格索引與線性係數。 / Cell indices and linear coefficients.
         * @param[in] weight 限制項權重。 / Constraint weight.
         * @param[in] target 限制方程的目標值。 / Target value of the constraint equation.
         * @par 輸入與捕獲 / Input and captures
         * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
         * @par 輸出與副作用 / Output and effects
         * 無回傳值；依上述功能更新捕獲的容器、狀態或繪圖輸出。 / No return value; updates captured containers, state or rendering as described above.
         * @endcond
         */
        auto row=[&](const std::vector<std::pair<size_t,double>>& coeff,double weight,double target=0.){double fixed=-target;for(const auto& term:coeff)if(unknown[term.first]<0)fixed+=term.second*residual[term.first];for(const auto& ti:coeff)if(unknown[ti.first]>=0){int i=unknown[ti.first];rhs[i]-=weight*ti.second*fixed;for(const auto& tj:coeff)if(unknown[tj.first]>=0)triples.emplace_back(i,unknown[tj.first],weight*ti.second*tj.second);}};
        for(size_t i:selected)if(active[i]) {
            std::vector<std::pair<size_t,double>> lap;int degree=0;
            for(int j:neighbors(i))if(j>=0&&active[size_t(j)]){++degree;lap.push_back({size_t(j),-1});if(i<size_t(j)){
                row({{i,1},{size_t(j),-1}},.15);
                if(result.appliedTension>0)row({{i,1},{size_t(j),-1}},result.appliedTension,prior[size_t(j)]-prior[i]);
            }}
            lap.push_back({i,double(degree)});row(lap,1.);
            if(result.appliedTension>0){double target=0;for(const auto& term:lap)target-=term.second*prior[term.first];row(lap,result.appliedTension,target);}
            // Penalize the full height Hessian: opposite curvatures must not
            // cancel as they can in a Laplacian-only constraint. The mixed term
            // makes the bending penalty approximately invariant to XY rotation.
            if(result.appliedTension>0&&o.sectionStraightening>0) {
                const int x=int(i%w),y=int(i/w);
                /**
                 * @cond LOCAL_CALLBACKS
                 * @brief 加入有效域內完整高度場的二階彎曲限制。 / Add full-height second-derivative constraints inside the active domain.
                 * @param[in] terms 格索引與線性係數。 / Cell indices and linear coefficients.
                 * @param[in] weight 限制項權重。 / Constraint weight.
                 * @par 輸入與捕獲 / Input and captures
                 * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
                 * @par 輸出與副作用 / Output and effects
                 * 無回傳值；依上述功能更新捕獲的容器、狀態或繪圖輸出。 / No return value; updates captured containers, state or rendering as described above.
                 * @endcond
                 */
                auto bending=[&](const std::vector<std::pair<size_t,double>>& terms,double weight){
                    for(const auto& term:terms)if(!active[term.first])return;
                    double target=0;for(const auto& term:terms)target-=term.second*prior[term.first];
                    row(terms,32*o.sectionStraightening*result.appliedTension*weight,target);
                };
                if(x>0&&x+1<int(w))bending({{i-1,1},{i,-2},{i+1,1}},1);
                if(y>0&&y+1<int(h))bending({{i-w,1},{i,-2},{i+w,1}},1);
                if(x>0&&x+1<int(w)&&y>0&&y+1<int(h)&&active[i-1]&&active[i+1]&&active[i-w]&&active[i+w])
                    bending({{i-w-1,1},{i-w+1,-1},{i+w-1,-1},{i+w+1,1}},.125);
            }
            if(unknown[i]>=0){double relative=std::min(1.,distance[i]/12);double screening=.0001+.03*relative*relative*relative*relative;triples.emplace_back(unknown[i],unknown[i],screening);}
        }
        Eigen::SparseMatrix<double> matrix{Eigen::Index(unknownCount),Eigen::Index(unknownCount)};matrix.setFromTriplets(triples.begin(),triples.end());
        Eigen::ConjugateGradient<Eigen::SparseMatrix<double>,Eigen::Lower|Eigen::Upper,Eigen::IncompleteCholesky<double>> solver;solver.setMaxIterations(600);solver.setTolerance(1e-6);solver.compute(matrix);
        if(solver.info()!=Eigen::Success){result.error="補償曲面矩陣分解失敗";return result;}
        Eigen::VectorXd solution=solver.solve(rhs);
        if(solver.info()!=Eigen::Success||!solution.allFinite()){result.error="補償曲面未收斂，保留實測";return result;}
        for(size_t i:selected)if(unknown[i]>=0)residual[i]=solution[unknown[i]];
        if(result.appliedTension>0&&o.sectionStraightening>0) {
            // Frozen first-pass endpoints define section secants. At an open
            // boundary the endpoint is the inferred height, never invented ground.
            // Each line stops at an inactive cell (wall/object/ground/distance veto).
            std::vector<double> bulge(n,0),directions(n,0);
            /**
             * @cond LOCAL_CALLBACKS
             * @brief 取得先驗與殘差相加後的格點高度。 / Get cell height as prior plus residual.
             * @param[in] i 有效格網或連通群索引。 / Valid grid or component index.
             * @par 輸入與捕獲 / Input and captures
             * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
             * @return 高度（m）。 / Height (m).
             * @endcond
             */
            auto height=[&](size_t i){return prior[i]+residual[i];};
            for(auto direction:{std::pair<int,int>{1,0},{0,1},{1,1},{1,-1}}) {
                const auto [dx,dy]=direction;
                /**
                 * @cond LOCAL_CALLBACKS
                 * @brief 沿截面方向前進一格，避免越界及跳過屏障角落。 / Advance one section cell without leaving the domain or crossing barrier corners.
                 * @param[in] i 有效格網或連通群索引。 / Valid grid or component index.
                 * @param[in] sign 前進方向符號，+1 或 -1。 / Advance sign, +1 or -1.
                 * @par 輸入與捕獲 / Input and captures
                 * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
                 * @return 有效鄰格索引，否則 -1。 / Valid neighbor index, otherwise -1.
                 * @endcond
                 */
                auto advance=[&](size_t i,int sign)->int {
                    int x=int(i%w)+sign*dx,y=int(i/w)+sign*dy;
                    if(x<0||y<0||x>=int(w)||y>=int(h))return -1;
                    size_t j=size_t(y)*w+size_t(x);
                    if(!active[j])return -1;
                    // A diagonal must not jump across a thin barrier corner.
                    if(dx&&dy&&(!active[size_t(int(i/w)+sign*dy)*w+i%w]||!active[(i/w)*w+size_t(int(i%w)+sign*dx)]))return -1;
                    return int(j);
                };
                for(size_t start:selected)if(unknown[start]>=0) {
                    int previous=advance(start,-1);
                    if(previous>=0&&unknown[size_t(previous)]>=0)continue;
                    std::vector<size_t> line;int j=int(start);
                    while(j>=0&&unknown[size_t(j)]>=0){line.push_back(size_t(j));j=advance(size_t(j),1);}
                    if(line.size()<3)continue;
                    size_t left=previous>=0?size_t(previous):line.front(),right=j>=0?size_t(j):line.back();
                    const double length=double(line.size()-1)+(previous>=0?1:0)+(j>=0?1:0);
                    for(size_t k=0;k<line.size();++k) {
                        size_t i=line[k];double t=(double(k)+(previous>=0?1:0))/length;
                        double chord=(1-t)*height(left)+t*height(right);
                        bulge[i]+=std::max(0.,height(i)-chord);directions[i]+=1;
                    }
                }
            }
            // A soft, downward-only target straightens convex sections without
            // moving measured cells. Keep the original smoothness terms to avoid
            // independent scanline seams. Do not iterate: endpoints stay frozen.
            for(size_t i:selected)if(unknown[i]>=0&&directions[i]>0) {
                double target=residual[i]-o.sectionStraightening*bulge[i]/directions[i];
                double weight=.1*result.appliedTension*std::min(1.,distance[i]/2);
                int k=unknown[i];matrix.coeffRef(k,k)+=weight;rhs[k]+=weight*target;
            }
            solver.compute(matrix);
            if(solver.info()!=Eigen::Success){result.error="截面平直化矩陣分解失敗";return result;}
            solution=solver.solve(rhs);
            if(solver.info()!=Eigen::Success||!solution.allFinite()){result.error="截面平直化未收斂，保留實測";return result;}
            for(size_t i:selected)if(unknown[i]>=0)residual[i]=solution[unknown[i]];
        }
    }
    if(result.reposeApplied&&unknownCount>0) {
        std::vector<double> flat(n,0);std::vector<unsigned char> freeDomain=active,adjustable(n,0);
        for(size_t i:selected)if(active[i]) {
            flat[i]=std::isfinite(observed[i])?observed[i]:std::max(0.,prior[i]+residual[i]);
            adjustable[i]=unknown[i]>=0;
            auto xy=position(i);
            if(walls&&walls->blocksXY(xy.x(),xy.y(),2*step))freeDomain[i]=0;
        }
        auto limited=limitReposeSlopes(flat,freeDomain,adjustable,w,h,step,result.reposeAngle);
        if(limited.valid) {
            result.reposeSlopeCells=limited.constrainedCells;result.reposeTopCells=limited.preservedTopCells;
            result.reposeExcessBefore=limited.excessBefore;result.reposeExcessAfter=limited.excessAfter;
            for(size_t i:selected)if(unknown[i]>=0)residual[i]=limited.heights[i]-prior[i];
        }else {result.reposeApplied=false;result.reposeNote=limited.error;}
    }
    std::vector<double> slopes;
    for(size_t i:selected)if(std::isfinite(observed[i]))for(int j:neighbors(i))if(j>=0&&std::isfinite(observed[size_t(j)]))slopes.push_back(std::abs(observed[i]-observed[size_t(j)])/step);
    const double maxSlope=std::clamp(quantile(slopes,.9)*1.8+.2,.5,4.);
    bool framed=false;
    for(size_t i:selected)if(active[i]) {
        result.area+=step*step;
        auto xy=position(i);
        double surfaceHeight=std::isfinite(observed[i])?observed[i]:std::max(0.,prior[i]+residual[i]);
        if(unknown[i]>=0) {
            double z=std::clamp(prior[i]+residual[i],0.,result.peakHigh+std::max(.5,fit.median*3));
            // 以相鄰實測限制接縫坡度，不移動實測也不以推估反證量測。
            // Limit seam slope against measured neighbors only; never alter measurements.
            double low=0,high=result.peakHigh+std::max(.5,fit.median*3);
            for(int j:neighbors(i))if(j>=0&&std::isfinite(observed[size_t(j)])){low=std::max(low,observed[size_t(j)]-maxSlope*step);high=std::min(high,observed[size_t(j)]+maxSlope*step);}
            if(low>high){++result.unknownCells;continue;}z=std::clamp(z,low,high);surfaceHeight=z;
            bool hit[8]{};const int dx[]{1,1,0,-1,-1,-1,0,1},dy[]{0,1,1,1,0,-1,-1,-1};
            for(int direction=0;direction<8;++direction)for(int r=1;r<=int(std::ceil(3/step));++r){int x=int(i%w)+dx[direction]*r,y=int(i/w)+dy[direction]*r;if(x<0||y<0||x>=int(w)||y>=int(h))break;size_t j=size_t(y)*w+size_t(x);if(wall[j]||!active[j])break;if(std::isfinite(observed[j])){hit[direction]=true;break;}}
            int hits=0,maxGap=0,gap=0;for(bool value:hit)hits+=value;for(int k=0;k<16;++k){if(hit[k%8])gap=0;else maxGap=std::max(maxGap,++gap);}
            Point point{float(xy.x()),float(xy.y()),float(z)};
            if(walls&&walls->blocksSurface(supportCenter.x(),supportCenter.y(),point)){++result.unknownCells;continue;}
            if(hits>=3&&maxGap<4&&distance[i]<=2.){result.local.push_back(point);result.localArea+=step*step;}
            else {result.model.push_back(point);result.modelArea+=step*step;double lo=1e300,hi=0;for(const auto& m:fit.alternatives){double value=std::max(0.,m.height(xy.x(),xy.y())+residual[i]);lo=std::min(lo,value);hi=std::max(hi,value);}result.modelHeightRange.push_back({float(std::min(lo,z)),float(std::max(hi,z))});}
        }
        Point p{float(xy.x()),float(xy.y()),float(surfaceHeight)};
        if(!framed){result.low=result.high=p;framed=true;}
        result.low={std::min(result.low.x,p.x),std::min(result.low.y,p.y),std::min(result.low.z,p.z)};
        result.high={std::max(result.high.x,p.x),std::max(result.high.y,p.y),std::max(result.high.z,p.z)};
        double x=xy.x()-step/2,y=xy.y()-step/2;
        if(i%w==0||!active[i-1])result.boundary.push_back({float(x),float(y),float(x),float(y+step)});
        if(i%w+1==w||!active[i+1])result.boundary.push_back({float(x+step),float(y),float(x+step),float(y+step)});
        if(i<w||!active[i-w])result.boundary.push_back({float(x),float(y),float(x+step),float(y)});
        if(i+w>=n||!active[i+w])result.boundary.push_back({float(x),float(y+step),float(x+step),float(y+step)});
    }
    if(best.ceiling<1e299) {
        for(auto* group:{&result.local,&result.model})for(auto& p:*group)p.z=float(std::min(double(p.z),best.ceiling));
    }
    RoiResult fineRoi=roi;
    if(o.smallGaps)constrainSparseSurface(points,fineRoi,result,step,
        /** @cond LOCAL_CALLBACKS
         * @brief 限制稀疏支點及補密於有效曲面域，不越牆、物件、地面或未知區。
         * Restrict sparse support and densification to the active surface without crossing barriers.
         * @param[in] p 候選量測或補點（m）。 / Candidate observation or estimate (m).
         * @return 通過有效域及實際高度檢查。 / True for a valid domain and actual height.
         * @endcond */
        [&](const Point& p){int j=index(p.x,p.y);if(j<0)return false;size_t i=size_t(j);
            return active[i]&&!wall[i]&&!rejected[i]&&p.z>=.25&&
                !(std::isfinite(observed[i])&&observed[i]<.25)&&
                !roi.excludesNeighbor(p.x,p.y)&&(!roi.objects||!roi.objects->blocksXY(p.x,p.y))&&
                (!walls||(!walls->isWallPoint(p)&&!walls->blocksSurface(supportCenter.x(),supportCenter.y(),p)));},
        /** @cond LOCAL_CALLBACKS
         * @brief 新補密點遵守高度範圍及平頂。 / Densified estimates respect height limits and flat tops.
         * @param[in] p 新補點（m）。 / New estimate (m).
         * @return 高度是否可接受。 / Whether height is acceptable.
         * @endcond */
        [&](const Point& p){return p.z<=result.peakHigh+std::max(.5,fit.median*3)&&p.z<=best.ceiling;});
    if(o.smallGaps) {
        /**
         * @cond LOCAL_CALLBACKS
         * @brief 查詢本階段禁止補點的 XY 區域。 / Query XY locations forbidden for this filling stage.
         * @param[in] x X 座標（m）。 / X coordinate (m).
         * @param[in] y Y 座標（m）。 / Y coordinate (m).
         * @par 輸入與捕獲 / Input and captures
         * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
         * @return true 表示候選位置受阻擋。 / True if the candidate location is blocked.
         * @endcond
         */
        auto blocked=[&](double x,double y) {
            if(roi.excludesNeighbor(x,y)||(roi.objects&&roi.objects->blocksXY(x,y)))return true;
            int j=index(x,y);if(j<0)return false;size_t k=size_t(j);
            return wall[k]||rejected[k]||(std::isfinite(observed[k])&&observed[k]<.25);
        };
        /**
         * @cond LOCAL_CALLBACKS
         * @brief 對候選補點執行料堆範圍、高度或牆面接受檢查。 / Apply pile-domain, height or wall acceptance checks to a candidate.
         * @param[in] p 輸入點或點雲（m）。 / Input point or point cloud (m).
         * @param[in] modelDominated 支撐是否以模型為主。 / Whether support is model-dominated.
         * @par 輸入與捕獲 / Input and captures
         * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
         * @return true 才可保留候選點。 / True only when the candidate may be retained.
         * @endcond
         */
        auto accept=[&](const Point& p,bool modelDominated) {
            if(walls&&(walls->blocksSurface(supportCenter.x(),supportCenter.y(),p)||walls->isWallPoint(p)))return false;
            int j=index(p.x,p.y);
            if(j>=0&&active[size_t(j)])return true;
            return !modelDominated&&fineRoi.contains(p);
        };
        runFineCompletion(points,fineRoi,result,2.,FineCompletionStage::Small,
            /** @cond LOCAL_CALLBACKS
             * @brief 對凍結的分塊支撐執行當前細補償。 / Run the current fine stage on frozen tile support.
             * @param[in] source 分塊量測（m）。 / Tile observations (m).
             * @param[in] region 保留全域成員規則的分塊 ROI。 / Tile ROI retaining global membership rules.
             * @param[in,out] target 附加推估點及局部統計。 / Appended estimates and tile statistics.
             * @par 輸出 / Output
             * 無回傳值；使用捕獲的全域屏障回呼。 / No return value; uses captured global barriers.
             * @endcond
             */
            [&](const std::vector<Point>& source,const RoiResult& region,CompletionResult& target){completeSmallGaps(source,region,target,blocked,accept);});
    }
    if(o.largeGaps) {
        /**
         * @cond LOCAL_CALLBACKS
         * @brief 查詢本階段禁止補點的 XY 區域。 / Query XY locations forbidden for this filling stage.
         * @param[in] x X 座標（m）。 / X coordinate (m).
         * @param[in] y Y 座標（m）。 / Y coordinate (m).
         * @par 輸入與捕獲 / Input and captures
         * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
         * @return true 表示候選位置受阻擋。 / True if the candidate location is blocked.
         * @endcond
         */
        auto blocked=[&](double x,double y) {
            if(roi.excludesNeighbor(x,y)||(roi.objects&&roi.objects->blocksXY(x,y)))return true;
            int j=index(x,y);if(j<0)return false;size_t k=size_t(j);
            return wall[k]||rejected[k]||(std::isfinite(observed[k])&&observed[k]<.25);
        };
        /**
         * @cond LOCAL_CALLBACKS
         * @brief 計算可用形狀假說的基準及高度敏感度範圍。 / Evaluate baseline height and sensitivity across accepted shape hypotheses.
         * @param[in] x X 座標（m）。 / X coordinate (m).
         * @param[in] y Y 座標（m）。 / Y coordinate (m).
         * @par 輸入與捕獲 / Input and captures
         * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
         * @return 基準、最低及最高高度（m）；非統計信賴區間。 / Baseline/minimum/maximum heights (m), not a confidence interval.
         * @endcond
         */
        auto priorRange=[&](double x,double y) {
            double z=best.height(x,y),lo=z,hi=z;
            for(const auto& m:fit.alternatives){double v=m.height(x,y);lo=std::min(lo,v);hi=std::max(hi,v);}
            return std::array<double,3>{z,lo,hi};
        };
        /**
         * @cond LOCAL_CALLBACKS
         * @brief 對候選補點執行料堆範圍、高度或牆面接受檢查。 / Apply pile-domain, height or wall acceptance checks to a candidate.
         * @param[in] p 輸入點或點雲（m）。 / Input point or point cloud (m).
         * @par 輸入與捕獲 / Input and captures
         * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
         * @return true 才可保留候選點。 / True only when the candidate may be retained.
         * @endcond
         */
        auto accept=[&](const Point& p) {
            return p.z<=result.peakHigh+std::max(.5,fit.median*3)&&
                (!walls||(!walls->blocksSurface(supportCenter.x(),supportCenter.y(),p)&&!walls->isWallPoint(p)));
        };
        runFineCompletion(points,fineRoi,result,o.maxExtrapolation, FineCompletionStage::Large,
            /** @cond LOCAL_CALLBACKS
             * @brief 對凍結的分塊支撐執行當前細補償。 / Run the current fine stage on frozen tile support.
             * @param[in] source 分塊量測（m）。 / Tile observations (m).
             * @param[in] region 保留全域成員規則的分塊 ROI。 / Tile ROI retaining global membership rules.
             * @param[in,out] target 附加推估點及局部統計。 / Appended estimates and tile statistics.
             * @par 輸出 / Output
             * 無回傳值；使用捕獲的全域屏障回呼。 / No return value; uses captured global barriers.
             * @endcond
             */
            [&](const std::vector<Point>& source,const RoiResult& region,CompletionResult& target){completeLargeGaps(source,region,target,o.maxExtrapolation,blocked,priorRange,accept);});
    }
    if(o.wallSeams&&walls) {
        /**
         * @cond LOCAL_CALLBACKS
         * @brief 查詢本階段禁止補點的 XY 區域。 / Query XY locations forbidden for this filling stage.
         * @param[in] x X 座標（m）。 / X coordinate (m).
         * @param[in] y Y 座標（m）。 / Y coordinate (m).
         * @par 輸入與捕獲 / Input and captures
         * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
         * @return true 表示候選位置受阻擋。 / True if the candidate location is blocked.
         * @endcond
         */
        auto blocked=[&](double x,double y) {
            if(roi.excludesNeighbor(x,y)||(roi.objects&&roi.objects->blocksXY(x,y)))return true;
            int j=index(x,y);if(j<0)return false;size_t k=size_t(j);
            // Coarse wall flags were evaluated at a different XY/Z. Seam repair
            // checks the actual interpolated 3-D segment against finite walls.
            return rejected[k]==1||(std::isfinite(observed[k])&&observed[k]<.25);
        };
        runFineCompletion(points,fineRoi,result,4.,FineCompletionStage::Seam,
            /** @cond LOCAL_CALLBACKS
             * @brief 對凍結的分塊支撐執行當前細補償。 / Run the current fine stage on frozen tile support.
             * @param[in] source 分塊量測（m）。 / Tile observations (m).
             * @param[in] region 保留全域成員規則的分塊 ROI。 / Tile ROI retaining global membership rules.
             * @param[in,out] target 附加推估點及局部統計。 / Appended estimates and tile statistics.
             * @par 輸出 / Output
             * 無回傳值；使用捕獲的全域屏障回呼。 / No return value; uses captured global barriers.
             * @endcond
             */
            [&](const std::vector<Point>& source,const RoiResult& region,CompletionResult& target){completeWallSeams(source,region,*walls,target,blocked);});
    }
    // 細補償也遵守同一平頂假設；量測保持原值。 / Fine estimates share the cap; observations stay fixed.
    if(best.ceiling<1e299) {
        for(auto* group:{&result.local,&result.model})for(auto& p:*group)p.z=float(std::min(double(p.z),best.ceiling));
        for(auto& range:result.modelHeightRange){range[0]=float(std::min(double(range[0]),best.ceiling));range[1]=float(std::min(double(range[1]),best.ceiling));}
    }
    if(best.ceiling<1e299&&walls) {
        std::vector<Point> local,model;std::vector<std::array<float,2>> ranges;
        for(const auto& p:result.local)if(!walls->blocksSurface(supportCenter.x(),supportCenter.y(),p)&&!walls->isWallPoint(p))local.push_back(p);
        for(size_t i=0;i<result.model.size();++i){const auto& p=result.model[i];
            if(walls->blocksSurface(supportCenter.x(),supportCenter.y(),p)||walls->isWallPoint(p))continue;
            model.push_back(p);ranges.push_back(result.modelHeightRange[i]);
        }
        result.local.swap(local);result.model.swap(model);result.modelHeightRange.swap(ranges);
    }
    if(o.smallGaps) {
        // 先保留真實小片，再判斷輸出孔洞，避免補面占格後讓小片失去恢復機會。
        // Restore real fragments before output holes are filled, preserving their recovery opportunity.
        result.valid=true;
        recoverMeasuredSurfaceIslands(points,fineRoi,result,walls,.15);
        std::set<std::array<float,3>> sparseKeys;
        for(const auto& p:result.sparseMeasurements)sparseKeys.insert({p.x,p.y,p.z});
        for(const auto& p:points)if(fineRoi.islandPoints.count({p.x,p.y,p.z})&&!roi.islandPoints.count({p.x,p.y,p.z})&&!sparseKeys.count({p.x,p.y,p.z}))result.recoveredIslandMeasurements.push_back(p);
    }
    if(o.smallGaps)completeEnclosedSurfaceHoles(points,fineRoi,result,
        /** @cond LOCAL_CALLBACKS
         * @brief 最終孔洞仍須符合粗域、距離、硬屏障、有限牆及平頂限制。
         * Final holes retain coarse-domain, distance, barrier, finite-wall and flat-top limits.
         * @param[in] p 候選調和補點（m）。 / Candidate harmonic estimate (m).
         * @return 是否允許保留。 / Whether retention is allowed.
         * @endcond */
        [&](const Point& p){int j=index(p.x,p.y);if(j<0)return false;size_t i=size_t(j);
            // 封閉洞若已有相容量測，可由凍結邊界取代不相容的解析先驗；硬拒絕仍保留。
            // Compatible observations inside enclosed holes may override a poor analytic prior, never hard vetoes.
            bool supportedCell=active[i]||(std::isfinite(observed[i])&&observed[i]>=.25&&std::abs(p.z-observed[i])<=.6);
            return supportedCell&&!wall[i]&&!rejected[i]&&p.z<=best.ceiling&&
                p.z<=result.peakHigh+std::max(.5,fit.median*3)&&!roi.excludesNeighbor(p.x,p.y)&&
                (!roi.objects||!roi.objects->blocksXY(p.x,p.y))&&
                (!walls||(!walls->isWallPoint(p)&&!walls->blocksSurface(supportCenter.x(),supportCenter.y(),p)));});
    if(o.objectOcclusions)completeObjectOcclusions(points,fineRoi,walls,result);
    result.valid=true;return result;
}

/**
 * @cond IMPLEMENTATION_NOTES
 * @brief 遮擋連續側坡後重建，與保留的實測高度比較。 / Reconstruct a withheld contiguous flank patch and compare with its measured heights.
 * @param[in] points 完整來源點雲（m），保留供幾何限制，不受預覽抽樣影響。 / Full source cloud (m), retained for geometric constraints and independent of preview sampling.
 * @param[in] roi 地面歸零座標中的有效料堆 ROI。 / Valid pile ROI in the ground-normalized frame.
 * @param[in] walls 有限牆面報告；指標為 nullptr 時不使用牆限制。 / Finite-wall report; a null pointer disables wall constraints.
 * @param[in] o 此階段設定；長度為公尺，角度另註。 / Stage options; lengths in meters unless otherwise specified.
 * @return 目標／重建格數與 MAE、RMSE（m），或 error；不代表不可見面的真實精度。 / Target/reconstructed counts and MAE/RMSE (m), or error; not unseen-surface accuracy.
 * @endcond
 */
CompletionValidation validatePileCompletion(const std::vector<Point>& points,const RoiResult& roi,const WallReport* walls,const CompletionOptions& o) {
    CompletionValidation result;
    if(!roi.valid||!std::isfinite(o.spacing)||o.spacing<.15||o.spacing>1){result.error="無效遮擋驗證參數";return result;}
    auto anchors=anchorsFor(points,roi,o.spacing);
    if(anchors.size()<300){result.error="遮擋驗證支點不足";return result;}
    std::vector<double> zs;for(const auto& a:anchors)zs.push_back(a.z);double lower=quantile(zs,.55),upper=quantile(zs,.8);
    Anchor center{};size_t best=0;
    for(size_t i=0;i<anchors.size();i+=std::max<size_t>(1,anchors.size()/300))if(anchors[i].z>=lower&&anchors[i].z<=upper) {
        size_t count=0;for(const auto& a:anchors)if(std::hypot(a.x-anchors[i].x,a.y-anchors[i].y)<3)++count;
        if(count>best){best=count;center=anchors[i];}
    }
    if(best<30){result.error="找不到足夠連續量測可做遮擋驗證";return result;}
    std::vector<Point> training;training.reserve(points.size());
    for(const auto& p:points)if(std::hypot(p.x-center.x,p.y-center.y)>=3)training.push_back(p);
    auto reconstructed=completePile(training,roi,walls,o);
    if(!reconstructed.valid){result.error=reconstructed.error;return result;}
    // Prefer the estimate closest to the original coarse cell center, so fine
    // points cannot overwrite a centered coarse estimate merely by iteration order.
    std::map<Key,std::pair<float,double>> filled;
    for(const auto* group:{&reconstructed.local,&reconstructed.model})for(const auto& p:*group) {
        Key key{static_cast<long long>(std::floor(p.x/o.spacing)),static_cast<long long>(std::floor(p.y/o.spacing))};
        double distance=std::hypot(p.x-(key.first+.5)*o.spacing,p.y-(key.second+.5)*o.spacing);
        auto it=filled.find(key);if(it==filled.end()||distance<it->second.second)filled[key]={p.z,distance};
    }
    double squared=0,absolute=0;
    for(const auto& a:anchors)if(std::hypot(a.x-center.x,a.y-center.y)<3){++result.targets;auto it=filled.find({static_cast<long long>(std::floor(a.x/o.spacing)),static_cast<long long>(std::floor(a.y/o.spacing))});if(it!=filled.end()){double error=it->second.first-a.z;squared+=error*error;absolute+=std::abs(error);++result.reconstructed;}}
    if(result.reconstructed){result.rmse=std::sqrt(squared/result.reconstructed);result.mae=absolute/result.reconstructed;}else result.error="遮擋區未產生可比較的補點";
    return result;
}
