/**
 * @file wall_seams.cpp
 * @brief 遵守牆面阻隔的實測與模型料面接縫補償。 / Wall-aware bridging of measured/model surface seams.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#include "wall_seams.h"
#include "roi.h"
#include "walls.h"
#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <queue>

namespace {
/** @brief 格網局部量測、支點或統計暫存；欄位用途依本模組定義。 / Module-local cell measurements, anchors or statistics. */
struct Cell {std::vector<Point> measured;Point anchor{};double low=0,high=0;bool real=false,model=false,hard=false;};
/** @brief 接縫插值的凍結鄰域支點、高度範圍及來源標記。 / Frozen seam support, height range and provenance. */
struct Support {Point point;double dx,dy,distance,low,high;bool real,model;};
// Exact 3-D segment test: both endpoint heights matter for tilted wall fragments.
/**
 * @brief 檢查三維接縫支撐線是否避開有限牆片，考慮兩端高度。 / Check a 3-D seam-support segment against finite walls using both endpoint heights.
 * @param[in] walls 有限牆面報告，含實測與推估牆片。 / Finite-wall report including observed and inferred strips.
 * @param[in] a 第一個幾何點或線段起點（m）。 / First geometric point or segment start (m).
 * @param[in] b 第二個幾何點或線段終點（m）。 / Second geometric point or segment end (m).
 * @return true 表示通過牆面阻隔檢查。 / True if wall-barrier checks pass.
 */
bool clearSegment(const WallReport& walls,const Point& a,const Point& b) {
    for(const auto& s:walls.strips){const auto& p=s.plane;double norm=std::hypot(p[0],p[1]);if(norm<1e-9)continue;
        double da=p[0]*a.x+p[1]*a.y+p[2]*a.z+p[3],db=p[0]*b.x+p[1]*b.y+p[2]*b.z+p[3];
        double t=(-p[1]*b.x+p[0]*b.y)/norm;
        double clearance=(!s.inferred&&b.z>=s.z0&&b.z<=s.z1)?walls.tolerance:.02;
        if(t>=s.t0&&t<=s.t1&&std::abs(db)/norm<=clearance)return false;
        if(da*db>=0)continue;
        double f=da/(da-db),x=a.x+f*(b.x-a.x),y=a.y+f*(b.y-a.y);t=(-p[1]*x+p[0]*y)/norm;
        if(t>=s.t0&&t<=s.t1)return false;
    }return true;
}
/**
 * @brief 檢查點是否位於有限牆片附近，供接縫局部補償。 / Check proximity to finite wall strips for local seam completion.
 * @param[in] walls 有限牆面報告，含實測與推估牆片。 / Finite-wall report including observed and inferred strips.
 * @param[in] point 查詢點，XYZ 單位公尺。 / Query point, XYZ in meters.
 * @return true 表示在允許的靠牆鄰域。 / True within the permitted wall neighborhood.
 */
bool nearWall(const WallReport& walls,const Point& point) {
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 檢查當前點與單一有限牆片的鄰近關係。 / Test current-point proximity to one finite wall strip.
     * @param[in] s 有限牆片。 / Finite wall strip.
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return true 表示符合靠牆距離及切向範圍。 / True within wall-distance and tangent limits.
     * @endcond
     */
    auto near=[&](const WallStrip& s){const auto& p=s.plane;double norm=std::hypot(p[0],p[1]);if(norm<1e-9)return false;double t=(-p[1]*point.x+p[0]*point.y)/norm;
        return t>=s.t0-.15&&t<=s.t1+.15&&std::abs(p[0]*point.x+p[1]*point.y+p[2]*point.z+p[3])/norm<=2.;};
    if(walls.spatialIndex.empty()){for(const auto& s:walls.strips)if(near(s))return true;return false;}
    long long x=static_cast<long long>(std::floor(point.x/2.)),y=static_cast<long long>(std::floor(point.y/2.));
    for(int dx=-1;dx<=1;++dx)for(int dy=-1;dy<=1;++dy){auto it=walls.spatialIndex.find({x+dx,y+dy});if(it!=walls.spatialIndex.end())for(size_t id:it->second)if(near(walls.strips[id]))return true;}
    return false;
}
}
/**
 * @cond IMPLEMENTATION_NOTES
 * @brief 以料堆側凍結支點銜接靠牆實測與模型接縫。 / Bridge measured/model seams near walls using frozen pile-side anchors.
 * @param[in] points 完整來源點雲（m），保留供幾何限制，不受預覽抽樣影響。 / Full source cloud (m), retained for geometric constraints and independent of preview sampling.
 * @param[in] roi 地面歸零座標中的有效料堆 ROI。 / Valid pile ROI in the ground-normalized frame.
 * @param[in] walls 有限牆面報告，含實測與推估牆片。 / Finite-wall report including observed and inferred strips.
 * @param[in,out] result 附加有效補點、同步範圍及計數；階段錯誤寫入對應 error 欄位。 / Append accepted estimates and update ranges/counts; stage errors use the corresponding error field.
 * @param[in] blocked XY 硬屏障回呼（m）；true 表示禁止補點。 / XY hard-barrier callback (m); true forbids filling.
 * @par 輸出與副作用 / Output and effects
 * 無回傳值；輸出為上述原地資料更新或物件／繪圖狀態變更。 / No return value; output is the in-place data or object/rendering state update described above.
 * @endcond
 */
void completeWallSeams(const std::vector<Point>& points,const RoiResult& roi,const WallReport& walls,
    CompletionResult& result,const std::function<bool(double,double)>& blocked) {
    if(walls.strips.empty())return;
    constexpr double step=.1,radius=2.;
    constexpr int reachCells=20;
    double x0=std::floor(std::min(roi.low.x,result.low.x)/step)*step-1,y0=std::floor(std::min(roi.low.y,result.low.y)/step)*step-1;
    double wf=std::ceil((std::max(roi.high.x,result.high.x)+1-x0)/step)+1,hf=std::ceil((std::max(roi.high.y,result.high.y)+1-y0)/step)+1;
    if(!std::isfinite(wf)||!std::isfinite(hf)||wf<3||hf<3||wf*hf>1000000){result.wallSeamError="靠牆接縫格網超限，保留既有曲面";return;}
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
    std::vector<Cell> cells(n);
    for(const auto& p:points){int j=index(p.x,p.y);if(j>=0)cells[size_t(j)].measured.push_back(p);}
    for(size_t i=0;i<n;++i){auto& c=cells[i];double x=x0+(i%w+.5)*step,y=y0+(i/w+.5)*step;c.hard=blocked(x,y);if(c.measured.empty())continue;
        auto range=std::minmax_element(c.measured.begin(),c.measured.end(),
        /**
         * @cond LOCAL_CALLBACKS
         * @brief 比較點高度以選擇格內代表點。 / Compare point heights to select cell representatives.
         * @param[in] a 比較或判斷用的輸入值，型別見函數簽章。 / Input value for comparison or membership; see signature for type.
         * @param[in] b 比較或判斷用的輸入值，型別見函數簽章。 / Input value for comparison or membership; see signature for type.
         * @par 輸入與捕獲 / Input and captures
         * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
         * @return 第一點較低時為 true。 / True if the first point is lower.
         * @endcond
         */
        [](const Point& a,const Point& b){return a.z<b.z;});
        if(range.first->z<.25||range.second->z-range.first->z>.6){c.hard=true;continue;}
        size_t k=(c.measured.size()-1)*4/5;std::nth_element(c.measured.begin(),c.measured.begin()+k,c.measured.end(),
        /**
         * @cond LOCAL_CALLBACKS
         * @brief 比較點高度以選擇格內代表點。 / Compare point heights to select cell representatives.
         * @param[in] a 比較或判斷用的輸入值，型別見函數簽章。 / Input value for comparison or membership; see signature for type.
         * @param[in] b 比較或判斷用的輸入值，型別見函數簽章。 / Input value for comparison or membership; see signature for type.
         * @par 輸入與捕獲 / Input and captures
         * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
         * @return 第一點較低時為 true。 / True if the first point is lower.
         * @endcond
         */
        [](const Point& a,const Point& b){return a.z<b.z;});
        c.anchor=c.measured[k];
        // Any rendered source point occupies the cell, even when the full-cell
        // P80 lies outside height-aware wall-contact ROI membership.
        std::vector<Point> rendered;
        for(const auto& p:c.measured)if(p.z>=.15&&roi.contains(p))rendered.push_back(p);
        if(!rendered.empty()){size_t r=(rendered.size()-1)*4/5;std::nth_element(rendered.begin(),rendered.begin()+r,rendered.end(),
        /**
         * @cond LOCAL_CALLBACKS
         * @brief 比較點高度以選擇格內代表點。 / Compare point heights to select cell representatives.
         * @param[in] a 比較或判斷用的輸入值，型別見函數簽章。 / Input value for comparison or membership; see signature for type.
         * @param[in] b 比較或判斷用的輸入值，型別見函數簽章。 / Input value for comparison or membership; see signature for type.
         * @par 輸入與捕獲 / Input and captures
         * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
         * @return 第一點較低時為 true。 / True if the first point is lower.
         * @endcond
         */
        [](const Point& a,const Point& b){return a.z<b.z;});c.anchor=rendered[r];c.real=true;}
        c.low=c.high=c.anchor.z;
    }
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 以凍結輸入累積支點或格網統計，略過受保護格。 / Accumulate anchors or grid statistics from frozen inputs, skipping protected cells.
     * @param[in] p 輸入點或點雲（m）。 / Input point or point cloud (m).
     * @param[in] low 高度下界（m）。 / Lower height bound (m).
     * @param[in] high 高度上界（m）。 / Upper height bound (m).
     * @param[in] model 是否屬模型支點。 / Whether this is a model anchor.
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @par 輸出與副作用 / Output and effects
     * 無回傳值；依上述功能更新捕獲的容器、狀態或繪圖輸出。 / No return value; updates captured containers, state or rendering as described above.
     * @endcond
     */
    auto add=[&](const Point& p,double low,double high,bool model){int j=index(p.x,p.y);if(j<0)return;auto& c=cells[size_t(j)];if(c.hard||!c.measured.empty()||c.real||c.model)return;c.anchor=p;c.low=low;c.high=high;c.model=model;};
    // Only model estimates supply the inferred side; local points remain occupied.
    std::vector<unsigned char> occupied(n);
    for(const auto& p:result.local){int j=index(p.x,p.y);if(j>=0)occupied[size_t(j)]=1;}
    for(size_t k=0;k<result.model.size();++k){const auto& p=result.model[k];int j=index(p.x,p.y);if(j>=0)occupied[size_t(j)]=1;auto range=k<result.modelHeightRange.size()?result.modelHeightRange[k]:std::array<float,2>{p.z,p.z};add(p,range[0],range[1],true);}
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 由實測或模型支點計算受限鄰域距離。 / Compute bounded neighborhood distance from observed or modeled anchors.
     * @param[in] real true 使用實測資料，false 使用補償資料。 / True for observations, false for estimates.
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 逐格步數，255 代表未到達。 / Per-cell step counts, with 255 for unreachable cells.
     * @endcond
     */
    auto reach=[&](bool real){
        std::vector<unsigned char> distance(n,255);std::queue<size_t> queue;
        for(size_t i=0;i<n;++i)if(!cells[i].hard&&(real?cells[i].real:cells[i].model)){distance[i]=0;queue.push(i);}
        while(!queue.empty()){size_t i=queue.front();queue.pop();if(distance[i]>=reachCells)continue;
            for(int dx=-1;dx<=1;++dx)for(int dy=-1;dy<=1;++dy){int x=int(i%w)+dx,y=int(i/w)+dy;if(x<0||y<0||x>=int(w)||y>=int(h))continue;size_t j=size_t(y)*w+size_t(x);if(distance[j]>distance[i]+1){distance[j]=distance[i]+1;queue.push(j);}}
        }return distance;
    };
    auto realReach=reach(true),modelReach=reach(false);
    std::vector<Support> support;support.reserve(128);
    for(size_t i=0;i<n;++i){const auto& c=cells[i];if(c.hard||c.real||occupied[i]||realReach[i]==255||modelReach[i]==255)continue;
        double x=x0+(i%w+.5)*step,y=y0+(i/w+.5)*step;
        // Conservative footprint prefilter only; never a wall veto at guessed Z.
        if(!walls.spatialIndex.empty()&&!walls.blocksXY(x,y,3.))continue;
        support.clear();int closestReal[16],closestModel[16];std::fill(closestReal,closestReal+16,-1);std::fill(closestModel,closestModel+16,-1);
        for(int dx=-reachCells;dx<=reachCells;++dx)for(int dy=-reachCells;dy<=reachCells;++dy){int ix=int(i%w)+dx,iy=int(i/w)+dy;if(ix<0||iy<0||ix>=int(w)||iy>=int(h))continue;const auto& a=cells[size_t(iy)*w+size_t(ix)];if(a.hard||(!a.real&&!a.model))continue;
            double ax=a.anchor.x-x,ay=a.anchor.y-y,d=std::hypot(ax,ay);if(d>radius||d<1e-6)continue;
            bool clear=true;int samples=std::max(std::abs(dx),std::abs(dy));for(int k=1;k<samples;++k){int xx=int(i%w)+int(std::round(double(dx)*k/samples)),yy=int(i/w)+int(std::round(double(dy)*k/samples));if(cells[size_t(yy)*w+size_t(xx)].hard){clear=false;break;}}if(!clear)continue;
            int sector=(int(std::floor(std::atan2(ay,ax)/(3.14159265358979323846/8)+.5))+16)%16;
            int id=int(support.size());support.push_back({a.anchor,ax,ay,d,a.low,a.high,a.real,a.model});int* slot=a.real?closestReal:closestModel;
            if(slot[sector]<0||d<support[size_t(slot[sector])].distance)slot[sector]=id;
        }
        int realCount=0,modelCount=0;for(const auto& a:support){realCount+=a.real;modelCount+=a.model;}if(realCount<3||modelCount<3)continue;
        int ar=-1,am=-1;double best=1e300;
        for(int r:closestReal)if(r>=0)for(int m:closestModel)if(m>=0){const auto& a=support[size_t(r)];const auto& b=support[size_t(m)];
            if((a.dx*b.dx+a.dy*b.dy)>-.5*a.distance*b.distance)continue;
            double span=std::hypot(a.dx-b.dx,a.dy-b.dy),offset=std::abs(a.dx*b.dy-a.dy*b.dx)/span;if(offset>.15)continue;
            double score=a.distance+b.distance;if(score<best&&std::abs(a.point.z-b.point.z)<=4*span&&clearSegment(walls,a.point,b.point)){best=score;ar=r;am=m;}
        }
        if(ar<0)continue;
        // Use the closest anchors in each direction, avoiding density-biased fits.
        std::vector<int> chosen;for(int k=0;k<16;++k){int a=closestReal[k],b=closestModel[k];if(a>=0)chosen.push_back(a);if(b>=0)chosen.push_back(b);}
        Eigen::Vector3d plane=Eigen::Vector3d::Zero();bool valid=true;
        for(int iteration=0;iteration<3;++iteration){Eigen::Matrix3d matrix=Eigen::Matrix3d::Zero();Eigen::Vector3d rhs=Eigen::Vector3d::Zero();
            for(int id:chosen){const auto& a=support[size_t(id)];Eigen::Vector3d row(a.dx,a.dy,1);double weight=1/(a.distance*a.distance+.01);if(iteration)weight*=std::min(1.,.15/std::max(1e-9,std::abs(row.dot(plane)-a.point.z)));matrix+=weight*row*row.transpose();rhs+=weight*row*a.point.z;}
            Eigen::LDLT<Eigen::Matrix3d> solver(matrix);if(solver.info()!=Eigen::Success||solver.vectorD().minCoeff()<1e-6){valid=false;break;}plane=solver.solve(rhs);if(!plane.allFinite()){valid=false;break;}
        }
        if(!valid||plane.head<2>().norm()>4||plane.z()<.25)continue;
        std::vector<double> errors;double low=1e300,high=-1e300,loDelta=0,hiDelta=0,totalWeight=0;
        for(int id:chosen){const auto& a=support[size_t(id)];errors.push_back(std::abs(plane.x()*a.dx+plane.y()*a.dy+plane.z()-a.point.z));low=std::min(low,double(a.point.z));high=std::max(high,double(a.point.z));double weight=1/(a.distance*a.distance+.01);totalWeight+=weight;loDelta+=weight*(a.low-a.point.z);hiDelta+=weight*(a.high-a.point.z);}
        size_t middle=errors.size()/2;std::nth_element(errors.begin(),errors.begin()+middle,errors.end());if(errors[middle]>.2||plane.z()<low-.1||plane.z()>high+.1)continue;
        const auto& a=support[size_t(ar)];const auto& b=support[size_t(am)];Point point{float(x),float(y),float(plane.z())};
        if(!nearWall(walls,point)||!clearSegment(walls,a.point,point)||!clearSegment(walls,b.point,point))continue;
        if(!c.measured.empty()&&std::abs(c.anchor.z-point.z)>.6)continue;
        result.model.push_back(point);result.modelHeightRange.push_back({float(std::min(double(point.z),point.z+loDelta/totalWeight)),float(std::max(double(point.z),point.z+hiDelta/totalWeight))});++result.wallSeamPoints;
        result.low={std::min(result.low.x,point.x),std::min(result.low.y,point.y),std::min(result.low.z,point.z)};result.high={std::max(result.high.x,point.x),std::max(result.high.y,point.y),std::max(result.high.z,point.z)};
    }
}
