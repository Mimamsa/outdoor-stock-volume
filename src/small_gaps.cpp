/**
 * @file small_gaps.cpp
 * @brief 使用凍結支點補局部小孔。 / Local small-gap filling with frozen anchors.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#include "small_gaps.h"
#include "roi.h"
#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <queue>

namespace {
/** @brief 格網局部量測、支點或統計暫存；欄位用途依本模組定義。 / Module-local cell measurements, anchors or statistics. */
struct Cell {std::vector<float> measured;double x=0,y=0,z=NAN,low=0,high=0;bool real=false,barrier=false,rendered=false,hidden=false,occupied=false;double hiddenHeight=NAN;};
/** @brief 凍結的實測或補償曲面支點（m）。 / Frozen measured or estimated surface anchor (m). */
struct Anchor {double x,y,z,low,high,weight;bool real;};
/**
 * @brief 以 nth_element 取得次序統計量，不修改呼叫端資料。 / Obtain an order statistic using nth_element without modifying caller data.
 * @param[in] values 數值副本，允許在函數內重排。 / Value copy, reordered internally.
 * @pre values 非空。 / values must be nonempty.
 * @return 排序後索引 size/2 的上中位數；輸入必須非空。 / Upper median at sorted index size/2; input must be nonempty.
 */
double median(std::vector<double> values){size_t i=values.size()/2;std::nth_element(values.begin(),values.begin()+i,values.end());return values[i];}
}
/**
 * @cond IMPLEMENTATION_NOTES
 * @brief 以凍結支點補局部細孔，不覆寫實測格。 / Fill small local gaps from frozen anchors without overwriting measured cells.
 * @param[in] points 完整來源點雲（m），保留供幾何限制，不受預覽抽樣影響。 / Full source cloud (m), retained for geometric constraints and independent of preview sampling.
 * @param[in] roi 地面歸零座標中的有效料堆 ROI。 / Valid pile ROI in the ground-normalized frame.
 * @param[in,out] result 附加有效補點、同步範圍及計數；階段錯誤寫入對應 error 欄位。 / Append accepted estimates and update ranges/counts; stage errors use the corresponding error field.
 * @param[in] blocked XY 硬屏障回呼（m）；true 表示禁止補點。 / XY hard-barrier callback (m); true forbids filling.
 * @param[in] accept 候選點接受回呼；true 才保留；若有 bool 參數則表示模型主導。 / Candidate acceptance callback; true retains it; an optional bool marks model-dominated support.
 * @par 輸出與副作用 / Output and effects
 * 無回傳值；輸出為上述原地資料更新或物件／繪圖狀態變更。 / No return value; output is the in-place data or object/rendering state update described above.
 * @endcond
 */
void completeSmallGaps(const std::vector<Point>& points,const RoiResult& roi,CompletionResult& result,
    const std::function<bool(double,double)>& blocked,const std::function<bool(const Point&,bool)>& accept) {
    constexpr double step=.1;
    double x0=std::floor(std::min(double(roi.low.x),double(result.low.x))/step)*step-1;
    double y0=std::floor(std::min(double(roi.low.y),double(result.low.y))/step)*step-1;
    double wf=std::ceil((std::max(double(roi.high.x),double(result.high.x))+1-x0)/step)+1;
    double hf=std::ceil((std::max(double(roi.high.y),double(result.high.y))+1-y0)/step)+1;
    if(!std::isfinite(wf)||!std::isfinite(hf)||wf<3||hf<3||wf*hf>1000000){result.smallGapError="小缺口格網超限，保留既有補償";return;}
    size_t w=size_t(wf),h=size_t(hf),n=w*h;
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
    auto index=[&](double x,double y)->int {double ix=std::floor((x-x0)/step),iy=std::floor((y-y0)/step);if(ix<0||iy<0||ix>=double(w)||iy>=double(h))return -1;return int(size_t(iy)*w+size_t(ix));};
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
    std::vector<Cell> cells(n);
    // 分別記錄原始量測與實際保留點；ROI 外量測不自動視為已呈現料面。
    // Track source occupancy separately from rendered measurements; omitted points are not visible anchors.
    for(const auto& p:points){int i=index(p.x,p.y);if(i>=0){auto& c=cells[size_t(i)];c.measured.push_back(p.z);c.x+=p.x;c.y+=p.y;c.rendered|=p.z>=.15&&roi.contains(p);}}
    for(size_t i=0;i<n;++i) {
        auto xy=position(i);auto& c=cells[i];c.barrier=blocked(xy.x(),xy.y());
        if(c.measured.empty()||c.barrier)continue;
        auto limits=std::minmax_element(c.measured.begin(),c.measured.end());
        // Multi-height vertical/occlusion cells are not reliable surface anchors.
        double minimum=*limits.first;
        if(*limits.second-minimum>.6)continue;
        size_t k=(c.measured.size()-1)*4/5;std::nth_element(c.measured.begin(),c.measured.begin()+k,c.measured.end());
        double z=c.measured[k];Point p{float(xy.x()),float(xy.y()),float(z)};
        if(z<.25)continue;
        // ROI 外的窄高度量測只作一致性檢查，不成為插值支點。
        // Omitted narrow-height observations validate estimates but never seed interpolation.
        if(!c.rendered){if(minimum>=.25){c.hidden=true;c.hiddenHeight=z;}continue;}
        if(!roi.contains(p))continue;
        c.z=c.low=c.high=z;c.real=true;c.x/=c.measured.size();c.y/=c.measured.size();
    }
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 以凍結輸入累積支點或格網統計，略過受保護格。 / Accumulate anchors or grid statistics from frozen inputs, skipping protected cells.
     * @param[in] p 輸入點或點雲（m）。 / Input point or point cloud (m).
     * @param[in] low 高度下界（m）。 / Lower height bound (m).
     * @param[in] high 高度上界（m）。 / Upper height bound (m).
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @par 輸出與副作用 / Output and effects
     * 無回傳值；依上述功能更新捕獲的容器、狀態或繪圖輸出。 / No return value; updates captured containers, state or rendering as described above.
     * @endcond
     */
    auto add=[&](const Point& p,double low,double high){int i=index(p.x,p.y);if(i<0)return;auto& c=cells[size_t(i)];c.occupied=true;if(c.barrier||!c.measured.empty()||std::isfinite(c.z))return;c.x=p.x;c.y=p.y;c.z=p.z;c.low=low;c.high=high;};
    for(const auto& p:result.local)add(p,p.z,p.z);
    for(size_t i=0;i<result.model.size();++i){const auto& p=result.model[i];auto range=i<result.modelHeightRange.size()?result.modelHeightRange[i]:std::array<float,2>{p.z,p.z};add(p,range[0],range[1]);}
    // ROI 漏點周圍八圈細格可作一次較寬的獨立插值，範圍只由輸入量測決定。
    // Empty cells within eight grid rings of omitted observations get one wider independent fit, never seeded by new estimates.
    std::vector<unsigned char> omittedReach(n,255);std::queue<size_t> queue;
    for(size_t i=0;i<n;++i)if(cells[i].hidden){omittedReach[i]=0;queue.push(i);}
    while(!queue.empty()){size_t i=queue.front();queue.pop();if(omittedReach[i]>=8)continue;
        for(int dx=-1;dx<=1;++dx)for(int dy=-1;dy<=1;++dy){int x=int(i%w)+dx,y=int(i/w)+dy;
            if(x<0||y<0||x>=int(w)||y>=int(h))continue;
            size_t j=size_t(y)*w+size_t(x);
            const auto& c=cells[j];if(c.barrier||(!c.measured.empty()&&!std::isfinite(c.z)&&!c.hidden))continue;
            if(omittedReach[j]>omittedReach[i]+1){omittedReach[j]=omittedReach[i]+1;queue.push(j);}
        }
    }
    // The cell anchors are now frozen. Added points never bridge a growing gap.
    std::vector<Anchor> anchors;anchors.reserve(256);
    for(size_t i=0;i<n;++i) {
        const auto& target=cells[i];if(target.barrier||target.occupied||(!target.measured.empty()&&!target.hidden)||std::isfinite(target.z))continue;
        for(int attempt=0;attempt<(target.hidden||omittedReach[i]==255?1:2);++attempt) {
            const bool repair=target.hidden||attempt>0;
            const double radius=repair?2.:.8;
            const int reach=repair?20:8;
            auto xy=position(i);
            if(target.hidden&&!accept(Point{float(xy.x()),float(xy.y()),float(target.hiddenHeight)},true))continue;
            int hits=0,realHits=0,maxGap=0,gap=0;bool hit[8]{},realHit[8]{};double nearest[8];std::fill(nearest,nearest+8,1e300);
            anchors.clear();
            for(int ox=-reach;ox<=reach;++ox)for(int oy=-reach;oy<=reach;++oy) {
                if(!ox&&!oy)continue;
                int x=int(i%w)+ox,y=int(i/w)+oy;if(x<0||y<0||x>=int(w)||y>=int(h))continue;
                const auto& c=cells[size_t(y)*w+size_t(x)];if(!std::isfinite(c.z)||c.barrier)continue;
                double ax=c.x-xy.x(),ay=c.y-xy.y(),distance=std::hypot(ax,ay);if(distance>radius||distance<1e-8)continue;
                // Do not borrow anchors through a hard wall/object/ground boundary.
                bool clear=true;int samples=std::max(std::abs(ox),std::abs(oy));
                for(int k=1;k<=samples;++k){int xx=int(i%w)+int(std::round(double(ox)*k/samples)),yy=int(i/w)+int(std::round(double(oy)*k/samples));const auto& crossed=cells[size_t(yy)*w+size_t(xx)];if(crossed.barrier||(!crossed.measured.empty()&&!std::isfinite(crossed.z)&&!crossed.hidden)){clear=false;break;}}
                if(!clear)continue;
                anchors.push_back({ax,ay,c.z,c.low,c.high,1/(distance*distance+.01),c.real});
                constexpr double pi=3.14159265358979323846;
                int sector=(int(std::floor(std::atan2(ay,ax)/(pi/4)+.5))+8)%8;
                hit[sector]=true;if(distance<nearest[sector]){nearest[sector]=distance;realHit[sector]=c.real;}
            }
            for(int d=0;d<8;++d){hits+=hit[d];realHits+=realHit[d];}
            if(hits<6||anchors.size()<8)continue;
            for(int k=0;k<16;++k){if(hit[k%8])gap=0;else maxGap=std::max(maxGap,++gap);}
            if(maxGap>2)continue;
            Eigen::Vector3d plane=Eigen::Vector3d::Zero();bool valid=true;
            for(int iteration=0;iteration<3;++iteration) {
                Eigen::Matrix3d matrix=Eigen::Matrix3d::Zero();Eigen::Vector3d rhs=Eigen::Vector3d::Zero();
                for(const auto& a:anchors){Eigen::Vector3d row(a.x,a.y,1);double weight=a.weight;if(iteration)weight*=std::min(1.,.12/std::max(1e-9,std::abs(row.dot(plane)-a.z)));matrix+=weight*row*row.transpose();rhs+=weight*row*a.z;}
                Eigen::LDLT<Eigen::Matrix3d> solver(matrix);if(solver.info()!=Eigen::Success||solver.vectorD().minCoeff()<1e-6){valid=false;break;}plane=solver.solve(rhs);
                if(!plane.allFinite()){valid=false;break;}
            }
            if(!valid||plane.head<2>().norm()>4||plane.z()<.25)continue;
            std::vector<double> errors;double lo=1e300,hi=-1e300,weights=0,lowerDelta=0,upperDelta=0;
            for(const auto& a:anchors){errors.push_back(std::abs(plane.x()*a.x+plane.y()*a.y+plane.z()-a.z));lo=std::min(lo,a.z);hi=std::max(hi,a.z);weights+=a.weight;lowerDelta+=a.weight*(a.low-a.z);upperDelta+=a.weight*(a.high-a.z);}
            if(median(errors)>.12||plane.z()<lo-.1||plane.z()>hi+.1)continue;
            if(target.hidden&&std::abs(plane.z()-target.hiddenHeight)>.6)continue;
            Point p{float(xy.x()),float(xy.y()),float(plane.z())};bool modelDominated=repair||realHits<4;
            if(!accept(p,modelDominated))continue;
            if(modelDominated){result.model.push_back(p);result.modelHeightRange.push_back({float(std::min(double(p.z),p.z+lowerDelta/weights)),float(std::max(double(p.z),p.z+upperDelta/weights))});++result.smallGapModelPoints;}
            else {result.local.push_back(p);++result.smallGapLocalPoints;}
            result.low={std::min(result.low.x,p.x),std::min(result.low.y,p.y),std::min(result.low.z,p.z)};
            result.high={std::max(result.high.x,p.x),std::max(result.high.y,p.y),std::max(result.high.z,p.z)};
            break;
        }
    }
}
