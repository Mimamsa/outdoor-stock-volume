/**
 * @file objects.cpp
 * @brief 依幾何證據排除分離的疑似剛性物件。 / Geometric exclusion of detached rigid-object candidates.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#include "objects.h"
#include "roi.h"
#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>

namespace {
using Key=std::pair<long long,long long>;
/** @brief 格網局部量測、支點或統計暫存；欄位用途依本模組定義。 / Module-local cell measurements, anchors or statistics. */
struct Cell {std::vector<size_t> points;int component=-1;};
/** @brief 格網連通群的量測索引與支撐資料。 / Measurement indices and support for a connected cell component. */
struct Component {std::vector<size_t> points;std::vector<Key> cells;size_t support=0;};
/** @brief 局部平面擬合用的點與統計資料。 / Point and statistical data for local plane fitting. */
struct Patch {std::vector<size_t> points;};
using XY=Eigen::Vector2d;
/**
 * @brief 計算二維有向叉積，用於方向及交點判斷。 / Compute the signed 2-D cross product for orientation and intersection tests.
 * @param[in] a 第一個幾何點或線段起點（m）。 / First geometric point or segment start (m).
 * @param[in] b 第二個幾何點或線段終點（m）。 / Second geometric point or segment end (m).
 * @param[in] c 第三個幾何點或另一線段起點（m）。 / Third geometric point or second-segment start (m).
 * @return 有向叉積（m²），正負表示旋轉方向。 / Signed cross product (m²), indicating orientation.
 */
double cross(const XY& a,const XY& b,const XY& c){return (b.x()-a.x())*(c.y()-a.y())-(b.y()-a.y())*(c.x()-a.x());}
/**
 * @brief 以單調鏈建立 XY 凸包。 / Construct an XY convex hull using a monotone chain.
 * @param[in] p 待排序的 XY 點副本（m）。 / Copy of XY points to sort (m).
 * @return 凸包頂點序列；退化輸入保留可用點。 / Hull vertices; degenerate input retains available points.
 */
std::vector<XY> hull(std::vector<XY> p) {
    std::sort(p.begin(),p.end(),
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 依 X 再 Y 排序凸包輸入。 / Sort hull input by X then Y.
     * @param[in] a 比較或判斷用的輸入值，型別見函數簽章。 / Input value for comparison or membership; see signature for type.
     * @param[in] b 比較或判斷用的輸入值，型別見函數簽章。 / Input value for comparison or membership; see signature for type.
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 第一點排序在前時為 true。 / True if the first point precedes the second.
     * @endcond
     */
    [](const XY& a,const XY& b){return a.x()<b.x()||(a.x()==b.x()&&a.y()<b.y());});
    p.erase(std::unique(p.begin(),p.end(),
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 辨識重複 XY 頂點。 / Identify duplicate XY vertices.
     * @param[in] a 比較或判斷用的輸入值，型別見函數簽章。 / Input value for comparison or membership; see signature for type.
     * @param[in] b 比較或判斷用的輸入值，型別見函數簽章。 / Input value for comparison or membership; see signature for type.
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 兩點相等時為 true。 / True for equal points.
     * @endcond
     */
    [](const XY& a,const XY& b){return a==b;}),p.end());
    std::vector<XY> out;
    for(const auto& v:p){while(out.size()>1&&cross(out[out.size()-2],out.back(),v)<=0)out.pop_back();out.push_back(v);}
    size_t lower=out.size();
    for(auto i=p.rbegin()+1;i!=p.rend();++i){while(out.size()>lower&&cross(out[out.size()-2],out.back(),*i)<=0)out.pop_back();out.push_back(*i);}
    if(out.size()>1)out.pop_back();
    return out;
}
/**
 * @brief 以有向邊檢查點是否位於凸多邊形內。 / Test point membership against oriented convex-polygon edges.
 * @param[in] polygon 凸包頂點序列（m）。 / Convex hull vertex sequence (m).
 * @param[in] p 查詢 XY 點（m）。 / Query XY point (m).
 * @return true 表示位於內部或容許誤差內的邊界。 / True inside or on the boundary within tolerance.
 */
bool inside(const std::vector<XY>& polygon,const XY& p){for(size_t i=0;i<polygon.size();++i)if(cross(polygon[i],polygon[(i+1)%polygon.size()],p)<-1e-9)return false;return polygon.size()>=3;}
}
bool ObjectReport::blocksXY(double x,double y) const {
    if(!std::isfinite(x)||!std::isfinite(y)||std::max(std::abs(x),std::abs(y))>1e12)return false;
    return excluded.count({static_cast<long long>(std::floor(x/cellSize)),static_cast<long long>(std::floor(y/cellSize))})!=0;
}
/**
 * @cond IMPLEMENTATION_NOTES
 * @brief 以緊湊分離群的屋頂與垂直面證據排除疑似剛性物件。 / Exclude compact detached objects using roof and vertical-plane evidence.
 * @param[in] points 完整來源點雲（m），保留供幾何限制，不受預覽抽樣影響。 / Full source cloud (m), retained for geometric constraints and independent of preview sampling.
 * @param[in,out] roi 更新物件排除遮罩、報告及統計；來源點不改變。 / Update object exclusion mask, report and statistics; source points stay unchanged.
 * @param[in] keepHeight 納入料堆的最低離地高度（m）。 / Minimum retained pile height above ground (m).
 * @par 輸出與副作用 / Output and effects
 * 無回傳值；輸出為上述原地資料更新或物件／繪圖狀態變更。 / No return value; output is the in-place data or object/rendering state update described above.
 * @endcond
 */
void excludeRigidObjects(const std::vector<Point>& points,RoiResult& roi,double keepHeight) {
    if(!roi.valid)return;
    // Reapplication is idempotent; rebuild the geometric ROI to change policy.
    if(roi.objects)return;
    auto report=std::make_shared<ObjectReport>();report->attempted=true;
    const double step=report->cellSize;
    std::map<Key,std::vector<size_t>> lowerBody;
    for(double seedHeight:{.4,.8,1.2,1.6,2.,2.4,2.8}) {
        std::map<Key,Cell> cells;
        for(size_t i=0;i<points.size();++i) {
            const auto& p=points[i];
            if(!std::isfinite(p.x)||!std::isfinite(p.y)||!std::isfinite(p.z)||std::max(std::abs(double(p.x)),std::abs(double(p.y)))>1e12){report->error="剛性物件檢查座標無效，保留 ROI";roi.objects=report;return;}
            if(p.z>=seedHeight)cells[{static_cast<long long>(std::floor(p.x/step)),static_cast<long long>(std::floor(p.y/step))}].points.push_back(i);
            if(cells.size()>500000){report->error="剛性物件格網超限，保留 ROI";roi.objects=report;return;}
        }
        std::vector<Component> components;std::vector<Key> queue;
        size_t dominant=0,bestSupport=0;
        for(auto& entry:cells)if(entry.second.component<0) {
            int id=int(components.size());components.emplace_back();auto& group=components.back();
            queue.clear();queue.push_back(entry.first);entry.second.component=id;
            for(size_t k=0;k<queue.size();++k) {
                auto key=queue[k];auto& cell=cells.at(key);group.cells.push_back(key);
                for(size_t i:cell.points){group.points.push_back(i);group.support+=roi.contains(points[i]);}
                for(int dx=-1;dx<=1;++dx)for(int dy=-1;dy<=1;++dy)if(dx||dy) {
                    Key next{key.first+dx,key.second+dy};auto it=cells.find(next);
                    if(it!=cells.end()&&it->second.component<0){it->second.component=id;queue.push_back(next);}
                }
            }
            if(group.support>bestSupport){bestSupport=group.support;dominant=size_t(id);}
        }
        report->components+=components.size();
        if(bestSupport<100)continue;
        // 首層已檢查座標及格數；低位支點只建一次索引，避免每個高層群重掃整份點雲。
        // Coordinates and cell limits were checked in the first slice; index lower returns once.
        if(seedHeight==1.6)for(size_t i=0;i<points.size();++i){const auto& p=points[i];
            if(p.z>=.4&&p.z<2.8)lowerBody[{static_cast<long long>(std::floor(p.x/step)),static_cast<long long>(std::floor(p.y/step))}].push_back(i);
        }
        for(size_t id=0;id<components.size();++id) {
            const auto& original=components[id];
            if(id==dominant||original.points.size()<150||original.support<50||original.cells.size()*step*step<1)continue;
            auto group=original;
            // 高層只用於斷開低位連接；幾何驗證仍須包含同足跡內的低位車體。
            // Higher slices separate low bridges; verify the lower body in the same footprint as well.
            if(seedHeight>1.2) {
                std::vector<size_t> lower;
                for(const auto& cell:group.cells){auto it=lowerBody.find(cell);if(it==lowerBody.end())continue;
                    for(size_t i:it->second)if(points[i].z<seedHeight)lower.push_back(i);
                }
                // 保持原來源順序，避免索引分組改變浮點累加及幾何擬合。
                // Preserve source order so indexing does not change floating-point fits.
                std::sort(lower.begin(),lower.end());group.points.insert(group.points.end(),lower.begin(),lower.end());
            }
            size_t alreadyExcluded=0;
            for(size_t i:group.points)alreadyExcluded+=report->blocksXY(points[i].x,points[i].y);
            if(alreadyExcluded*2>=group.points.size())continue;
            ObjectCandidate candidate;candidate.points=group.points.size();candidate.low=candidate.high=points[group.points.front()];
            Eigen::Vector2d mean=Eigen::Vector2d::Zero();std::vector<double> heights;
            for(size_t i:group.points){const auto& p=points[i];mean+=XY(p.x,p.y);heights.push_back(p.z);candidate.low={std::min(candidate.low.x,p.x),std::min(candidate.low.y,p.y),std::min(candidate.low.z,p.z)};candidate.high={std::max(candidate.high.x,p.x),std::max(candidate.high.y,p.y),std::max(candidate.high.z,p.z)};}
            mean/=double(group.points.size());Eigen::Matrix2d covariance=Eigen::Matrix2d::Zero();
            for(size_t i:group.points){auto d=(XY(points[i].x,points[i].y)-mean).eval();covariance+=d*d.transpose();}
            Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> eig(covariance);
            if(eig.info()!=Eigen::Success)continue;
            XY major=eig.eigenvectors().col(1),minor(-major.y(),major.x()),lo=XY::Constant(1e300),hi=-lo;
            for(size_t i:group.points){XY d=XY(points[i].x,points[i].y)-mean,q(major.dot(d),minor.dot(d));lo=lo.cwiseMin(q);hi=hi.cwiseMax(q);}
            candidate.length=std::max(hi.x()-lo.x(),hi.y()-lo.y());candidate.width=std::min(hi.x()-lo.x(),hi.y()-lo.y());
            double span=candidate.high.z-candidate.low.z;
            size_t quantile=(heights.size()-1)*95/100;std::nth_element(heights.begin(),heights.begin()+quantile,heights.end());
            bool tall=span>6.5||heights[quantile]>7.5;
            if(candidate.length<2||candidate.length>16||candidate.width<.8||candidate.width>8||candidate.length>candidate.width*5||span<1.2||span>16||candidate.low.z>2.5)continue;
            // Multiple local scales reduce sensitivity to one arbitrary patch origin.
            std::vector<unsigned char> vertical(group.points.size()),roof(group.points.size()),planar(group.points.size());
            size_t roofPatches=0,verticalPatches=0;
            for(double size:{.5,.75}) {
                std::map<std::array<long long,3>,Patch> patches;
                for(size_t j=0;j<group.points.size();++j){const auto& p=points[group.points[j]];patches[{static_cast<long long>(std::floor(p.x/size)),static_cast<long long>(std::floor(p.y/size)),static_cast<long long>(std::floor(p.z/size))}].points.push_back(j);}
                for(const auto& entry:patches) {
                    const auto& indices=entry.second.points;if(indices.size()<10)continue;
                    Eigen::Vector3d center=Eigen::Vector3d::Zero();
                    for(size_t j:indices){const auto& p=points[group.points[j]];center+=Eigen::Vector3d(p.x,p.y,p.z);}center/=double(indices.size());
                    Eigen::Matrix3d cov=Eigen::Matrix3d::Zero();
                    for(size_t j:indices){const auto& p=points[group.points[j]];auto d=(Eigen::Vector3d(p.x,p.y,p.z)-center).eval();cov+=d*d.transpose();}
                    Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> fit(cov/double(indices.size()));
                    if(fit.info()!=Eigen::Success||fit.eigenvalues()[0]>.0049||fit.eigenvalues()[1]<.005)continue;
                    double nz=std::abs(fit.eigenvectors()(2,0));bool side=nz<.25,top=nz>.95&&center.z()>candidate.low.z+.8&&center.z()>1.2&&
                        (!tall||(center.z()<=candidate.low.z+6.5&&center.z()<=7.5));
                    verticalPatches+=side;roofPatches+=top;
                    for(size_t j:indices){planar[j]=1;vertical[j]|=side;roof[j]|=top;}
                }
            }
            size_t sides=std::accumulate(vertical.begin(),vertical.end(),size_t(0)),tops=std::accumulate(roof.begin(),roof.end(),size_t(0));
            candidate.verticalFraction=double(sides)/group.points.size();candidate.roofFraction=double(tops)/group.points.size();
            if(verticalPatches<2||roofPatches<2||sides<50||tops<30||candidate.verticalFraction<.08||candidate.roofFraction<.003||std::accumulate(planar.begin(),planar.end(),size_t(0))<group.points.size()*.2)continue;
            if(tall) {
                // 先獨立驗證低位車體，不能僅靠高桿／高牆本身的垂直面通過。
                // Verify the lower body independently; a tall pole or wall alone is insufficient.
                std::vector<double> roofHeights;
                for(size_t j=0;j<group.points.size();++j)if(roof[j])roofHeights.push_back(points[group.points[j]].z);
                size_t middle=roofHeights.size()/2;std::nth_element(roofHeights.begin(),roofHeights.begin()+middle,roofHeights.end());
                double bodyTop=roofHeights[middle]+.75;size_t body=0,bodySides=0,bodyPlanar=0;std::vector<XY> upper;
                for(size_t j=0;j<group.points.size();++j){const auto& p=points[group.points[j]];
                    if(p.z<=bodyTop){++body;bodySides+=vertical[j];bodyPlanar+=planar[j];}else upper.emplace_back(p.x,p.y);
                }
                if(body<150||bodySides<50||bodySides<.08*body||bodyPlanar<.2*body||upper.size()<20)continue;
                XY upperMean=XY::Zero();for(const auto& q:upper)upperMean+=q;upperMean/=double(upper.size());
                Eigen::Matrix2d upperCov=Eigen::Matrix2d::Zero();for(const auto& q:upper){auto d=(q-upperMean).eval();upperCov+=d*d.transpose();}
                Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> upperFit(upperCov);if(upperFit.info()!=Eigen::Success)continue;
                XY upperLo=XY::Constant(1e300),upperHi=-upperLo;
                for(const auto& q:upper){auto uv=(upperFit.eigenvectors().transpose()*(q-upperMean)).eval();upperLo=upperLo.cwiseMin(uv);upperHi=upperHi.cwiseMax(uv);}
                if(std::min(upperHi.x()-upperLo.x(),upperHi.y()-upperLo.y())>std::max(1.5,candidate.width*.6))continue;
                candidate.raisedArm=true;
            }
            report->candidates.push_back(candidate);
            std::vector<XY> corners;
            for(const auto& key:group.cells)for(int dx:{0,1})for(int dy:{0,1})corners.emplace_back((key.first+dx)*step,(key.second+dy)*step);
            auto polygon=hull(std::move(corners));
            long long x0=static_cast<long long>(std::floor(candidate.low.x/step)),x1=static_cast<long long>(std::floor(candidate.high.x/step));
            long long y0=static_cast<long long>(std::floor(candidate.low.y/step)),y1=static_cast<long long>(std::floor(candidate.high.y/step));
            std::set<Key> footprint;
            for(long long x=x0;x<=x1;++x)for(long long y=y0;y<=y1;++y)if(inside(polygon,XY((x+.5)*step,(y+.5)*step)))footprint.insert({x,y});
            for(const auto& key:footprint)for(int dx=-1;dx<=1;++dx)for(int dy=-1;dy<=1;++dy) {
                Key neighbor{key.first+dx,key.second+dy};auto other=cells.find(neighbor);
                // Never cut occupied cells belonging to another measured component.
                if(other==cells.end()||other->second.component==int(id))report->excluded.insert(neighbor);
            }
            std::array<Point,8> box;
            for(int k=0;k<8;++k){XY xy=mean+major*(k&1?hi.x():lo.x())+minor*(k&2?hi.y():lo.y());box[k]={float(xy.x()),float(xy.y()),k&4?candidate.high.z:0.f};}
            for(int k=0;k<8;++k)for(int bit:{1,2,4})if(!(k&bit)){const auto& a=box[k];const auto& b=box[k|bit];report->outlines.push_back({a.x,a.y,a.z,b.x,b.y,b.z});}
        }
    }
    size_t before=roi.pointCount;roi.objects=report;
    if(report->candidates.empty())return;
    // Clear only coarse cells fully covered by the fine exclusion footprint.
    for(size_t y=0;y<roi.height;++y)for(size_t x=0;x<roi.width;++x)if(roi.mask[y*roi.width+x]) {
        bool covered=true;int samples=std::max(1,int(std::ceil(roi.cellSize/step)));
        for(int dx=0;dx<samples;++dx)for(int dy=0;dy<samples;++dy)covered&=report->blocksXY(roi.x0+(x+(dx+.5)/samples)*roi.cellSize,roi.y0+(y+(dy+.5)/samples)*roi.cellSize);
        if(covered)roi.mask[y*roi.width+x]=0;
    }
    refreshRoiStatistics(points,roi,keepHeight);
    report->removedPoints=before>=roi.pointCount?before-roi.pointCount:0;
}
