/**
 * @file walls.cpp
 * @brief 有限牆面偵測、查詢與接觸精修。 / Finite-wall detection, queries and contact refinement.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#include "walls.h"
#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <map>
#include <random>

namespace {
/** @brief 局部平面擬合用的點與統計資料。 / Point and statistical data for local plane fitting. */
struct Patch {
    size_t count=0;
    Eigen::Vector3d mean=Eigen::Vector3d::Zero();
    Eigen::Matrix3d m2=Eigen::Matrix3d::Zero();
    double z0=1e300,z1=-1e300;
    /**
     * @brief 以線上算法累積點數、均值、二階矩及高度範圍。 / Accumulate count, mean, second moment and height range online.
     * @param[in] p 輸入幾何點（m）。 / Input geometric point (m).
     * @par 輸出與副作用 / Output and effects
     * 無回傳值；輸出為上述原地資料更新或物件／繪圖狀態變更。 / No return value; output is the in-place data or object/rendering state update described above.
     */
    void add(const Point& p) {
        Eigen::Vector3d value(p.x,p.y,p.z),delta=value-mean;
        ++count;mean+=delta/double(count);m2+=delta*(value-mean).transpose();
        z0=std::min(z0,double(p.z));z1=std::max(z1,double(p.z));
    }
};
using Key=std::array<long long,3>;
/** @brief 帶有局部統計及法向的實測牆候選。 / Observed wall candidate with local statistics and normal. */
struct Seed {Patch patch;Eigen::Vector3d normal;};
/**
 * @brief 判斷單位平面法向是否近水平，即平面近垂直。 / Test whether a unit plane normal is nearly horizontal.
 * @param[in] n 單位法向量。 / Unit normal vector.
 * @return true 表示符合近垂直牆片條件。 / True for a near-vertical wall plane.
 */
bool vertical(const Eigen::Vector3d& n){return std::abs(n.z())<=.174;}
/**
 * @brief 追加有限牆片並同步空間索引與顯示輪廓。 / Append a finite wall strip and update its spatial index and outlines.
 * @param[in,out] report 新增牆片、2 m XY 索引及輪廓的報告。 / Report receiving the strip, 2 m XY index and outlines.
 * @param[in] strip 具有有效平面及有限切向／高度範圍的牆片。 / Strip with a valid plane and finite tangent/height extents.
 * @par 輸出與副作用 / Output and effects
 * 無回傳值；輸出為上述原地資料更新或物件／繪圖狀態變更。 / No return value; output is the in-place data or object/rendering state update described above.
 */
void appendStrip(WallReport& report,const WallStrip& strip) {
    const auto& n=strip.plane;double xy=std::hypot(n[0],n[1]);
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 從牆切向座標及高度還原 XYZ。 / Recover XYZ from wall tangent coordinate and height.
     * @param[in] t 牆面切向座標（m）。 / Wall tangent coordinate (m).
     * @param[in] z 高度或格網高度陣列（m），依型別區分。 / Height or grid-height array (m), as indicated by type.
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 牆片上的點（m）。 / Point on the wall strip (m).
     * @endcond
     */
    auto point=[&](double t,double z){double offset=-(n[3]+n[2]*z)/xy;return Point{float((n[0]*offset-n[1]*t)/xy),float((n[1]*offset+n[0]*t)/xy),float(z)};};
    auto a=point(strip.t0,strip.z0),b=point(strip.t1,strip.z0),c=point(strip.t1,strip.z1),d=point(strip.t0,strip.z1);
    size_t id=report.strips.size();report.strips.push_back(strip);
    double xmin=std::min({a.x,b.x,c.x,d.x})-1.,xmax=std::max({a.x,b.x,c.x,d.x})+1.;
    double ymin=std::min({a.y,b.y,c.y,d.y})-1.,ymax=std::max({a.y,b.y,c.y,d.y})+1.;
    for(long long x=static_cast<long long>(std::floor(xmin/2));x<=static_cast<long long>(std::floor(xmax/2));++x)
        for(long long y=static_cast<long long>(std::floor(ymin/2));y<=static_cast<long long>(std::floor(ymax/2));++y)report.spatialIndex[{x,y}].push_back(id);
    for(auto pair:{std::pair<Point,Point>{a,b},{b,c},{c,d},{d,a}})report.outlines.push_back({pair.first.x,pair.first.y,pair.first.z,pair.second.x,pair.second.y,pair.second.z});
}
// Refine residual geometry only beside already supported walls, without growing
// the set of parent walls or inventing endpoint runs for these small patches.
/**
 * @brief 僅在既有牆旁辨識局部殘牆，不遞迴擴張母牆。 / Identify local residual wall patches without recursively growing parent walls.
 * @param[in] points 完整來源點雲（m），保留供幾何限制，不受預覽抽樣影響。 / Full source cloud (m), retained for geometric constraints and independent of preview sampling.
 * @param[in,out] report 加入實測支撐殘牆片及接觸計數。 / Receives observed residual strips and contact counts.
 * @param[in] inferredOnly true 時只針對推估母牆周圍精修。 / If true, refine only near inferred parent strips.
 * @par 輸出與副作用 / Output and effects
 * 無回傳值；輸出為上述原地資料更新或物件／繪圖狀態變更。 / No return value; output is the in-place data or object/rendering state update described above.
 */
void refineContacts(const std::vector<Point>& points,WallReport& report,bool inferredOnly=false) {
    const size_t parents=report.strips.size();
    std::vector<std::pair<double,double>> heights(parents);
    for(size_t i=0;i<parents;++i) {
        heights[i]={report.strips[i].z0,report.strips[i].z1};
        for(size_t j=0;j<parents;++j)if(report.strips[i].plane==report.strips[j].plane) {
            heights[i].first=std::min(heights[i].first,report.strips[j].z0);
            heights[i].second=std::max(heights[i].second,report.strips[j].z1);
        }
    }
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 搜尋相容的鄰近母牆，選擇最近的平面偏距。 / Find a compatible nearby parent wall and its closest plane offset.
     * @param[in] p 輸入點或點雲（m）。 / Input point or point cloud (m).
     * @param[in] normal 可選相容法向量；nullptr 不限制方向。 / Optional compatible normal; null ignores orientation.
     * @param[in,out] offset 輸出有號牆距（m）；nullptr 不輸出。 / Receives signed wall distance (m); null skips output.
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 是否找到母牆；可選 offset 另輸出有號距離。 / Whether a parent is found; optional offset receives signed distance.
     * @endcond
     */
    auto nearWall=[&](const Point& p,const Eigen::Vector3d* normal,double* offset=nullptr) {
        bool found=false;double best=.4;
        auto it=report.spatialIndex.find({static_cast<long long>(std::floor(p.x/2)),static_cast<long long>(std::floor(p.y/2))});
        if(it==report.spatialIndex.end())return false;
        for(size_t id:it->second)if(id<parents&&(!inferredOnly||report.strips[id].inferred)) {
            const auto& s=report.strips[id];const auto& n=s.plane;double xy=std::hypot(n[0],n[1]);
            double t=(-n[1]*p.x+n[0]*p.y)/xy;
            if(t<s.t0-.25||t>s.t1+.25||p.z<heights[id].first-.5||p.z>heights[id].second+.5)continue;
            if(std::abs(n[0]*p.x+n[1]*p.y+n[2]*p.z+n[3])/xy>.4)continue;
            if(normal&&std::abs(normal->dot(Eigen::Vector3d(n[0],n[1],n[2])))<.985)continue;
            double signedDistance=(n[0]*p.x+n[1]*p.y+n[2]*p.z+n[3])/xy;
            if(std::abs(signedDistance)<=best){best=std::abs(signedDistance);if(offset)*offset=signedDistance;found=true;}
        }
        return found;
    };
    /** @brief 殘牆候選的統計與原始點索引。 / Residual-wall statistics and source point indices. */
    struct Residual {Patch stats;std::vector<size_t> indices;};
    std::map<std::array<long long,4>,Residual> patches;
    for(size_t i=0;i<points.size();++i) {
        double offset=0;if(!nearWall(points[i],nullptr,&offset))continue;
        // Separate offset surfaces before PCA: residual parent-wall points must
        // not make a nearby parallel fragment appear thick and non-planar.
        const auto& p=points[i];auto& patch=patches[{static_cast<long long>(std::floor(p.x)),static_cast<long long>(std::floor(p.y)),static_cast<long long>(std::floor(p.z/1.5)),static_cast<long long>(std::floor(offset/.12))}];
        patch.stats.add(p);patch.indices.push_back(i);
    }
    for(const auto& entry:patches) {
        const auto& patch=entry.second;const auto& s=patch.stats;
        if(s.count<12||s.z1-s.z0<.55)continue;
        Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> eig(s.m2/double(s.count));
        if(eig.info()!=Eigen::Success||eig.eigenvalues()[0]>.0064||eig.eigenvalues()[1]<.01)continue;
        Eigen::Vector3d normal=eig.eigenvectors().col(0);
        Point center{float(s.mean.x()),float(s.mean.y()),float(s.mean.z())};
        if(!vertical(normal)||!nearWall(center,&normal))continue;
        double xy=std::hypot(normal.x(),normal.y()),t0=1e300,t1=-1e300;
        for(size_t i:patch.indices){const auto& p=points[i];double t=(-normal.y()*p.x+normal.x()*p.y)/xy;t0=std::min(t0,t);t1=std::max(t1,t);}
        if(t1-t0<.25)continue;
        appendStrip(report,{{normal.x(),normal.y(),normal.z(),-normal.dot(s.mean)},t0-.05,t1+.05,s.z0-.05,s.z1+.05});
        ++report.contactFragments;
    }
}

}
bool WallReport::isWallPoint(const Point& p,double tolerance) const {
    if(tolerance<0)tolerance=this->tolerance;
    if(!std::isfinite(p.x)||!std::isfinite(p.y)||std::abs(double(p.x))>1e12||std::abs(double(p.y))>1e12)return false;
    auto entry=spatialIndex.find({static_cast<long long>(std::floor(p.x/2.)),static_cast<long long>(std::floor(p.y/2.))});
    if(entry==spatialIndex.end())return false;
    for(size_t id:entry->second) {
        const auto& s=strips[id];if(s.inferred)continue;const auto& n=s.plane;double xy=std::hypot(n[0],n[1]);
        double t=(-n[1]*p.x+n[0]*p.y)/xy;
        if(t<s.t0||t>s.t1||p.z<s.z0||p.z>s.z1)continue;
        if(std::abs(n[0]*p.x+n[1]*p.y+n[2]*p.z+n[3])<=tolerance)return true;
    }
    return false;
}
bool WallReport::blocksXY(double x,double y,double cellSize) const {
    if(!std::isfinite(x)||!std::isfinite(y)||std::abs(x)>1e12||std::abs(y)>1e12)return false;
    const long long gx=static_cast<long long>(std::floor(x/2.)),gy=static_cast<long long>(std::floor(y/2.));
    int radius=cellSize<=1?0:int(std::ceil(cellSize*.707107/2));
    for(int dx=-radius;dx<=radius;++dx)for(int dy=-radius;dy<=radius;++dy) {
        auto entry=spatialIndex.find({gx+dx,gy+dy});if(entry==spatialIndex.end())continue;
        for(size_t id:entry->second) {
            const auto& s=strips[id];const auto& n=s.plane;double xy=std::hypot(n[0],n[1]);
            const double t=(-n[1]*x+n[0]*y)/xy,half=cellSize*.707107;
            if(t<s.t0-half||t>s.t1+half)continue;
            const double zm=(s.z0+s.z1)/2;
            const double offset=std::abs(n[0]*x+n[1]*y+n[2]*zm+n[3])/xy;
            if(offset<=half+tolerance/xy+std::abs(n[2])*(s.z1-s.z0)/2/xy)return true;
        }
    }
    return false;
}
bool WallReport::crossesXY(double fromX,double fromY,double toX,double toY) const {
    for(const auto& s:strips) {
        const auto& p=s.plane;double z=(s.z0+s.z1)/2;
        double from=p[0]*fromX+p[1]*fromY+p[2]*z+p[3];
        double to=p[0]*toX+p[1]*toY+p[2]*z+p[3];
        if(from*to>=0)continue;
        double fraction=from/(from-to),x=fromX+fraction*(toX-fromX),y=fromY+fraction*(toY-fromY);
        double t=(-p[1]*x+p[0]*y)/std::hypot(p[0],p[1]);
        if(t>=s.t0&&t<=s.t1)return true;
    }
    return false;
}
bool WallReport::blocksSurface(double fromX,double fromY,const Point& point,double clearance) const {
    for(const auto& s:strips) {
        const auto& p=s.plane;double xy=std::hypot(p[0],p[1]);
        double from=p[0]*fromX+p[1]*fromY+p[2]*point.z+p[3];
        double to=p[0]*point.x+p[1]*point.y+p[2]*point.z+p[3];
        double t=(-p[1]*point.x+p[0]*point.y)/xy;
        if(t>=s.t0&&t<=s.t1&&std::abs(to)/xy<=clearance)return true;
        if(from*to>=0)continue;
        double f=from/(from-to),x=fromX+f*(point.x-fromX),y=fromY+f*(point.y-fromY);
        t=(-p[1]*x+p[0]*y)/xy;
        if(t>=s.t0&&t<=s.t1)return true;
    }
    return false;
}
/**
 * @cond IMPLEMENTATION_NOTES
 * @brief 偵測有限近垂直牆片並去除有實測幾何支撐的牆點。 / Detect finite near-vertical walls and remove geometrically supported wall points.
 * @param[in,out] points 地面歸零點雲，原地刪除牆點，保留點不移動。 / Ground-aligned cloud; wall points removed in place, survivors unchanged.
 * @param[in] o 此階段設定；長度為公尺，角度另註。 / Stage options; lengths in meters unless otherwise specified.
 * @return 有限牆片、索引、輪廓與刪除統計；失敗原因存 error。 / Finite strips, index, outlines and removal statistics; error explains failure.
 * @endcond
 */
WallReport detectAndRemoveWalls(std::vector<Point>& points,const WallOptions& o) {
    WallReport report;report.tolerance=o.distance;if(!o.enabled)return report;report.attempted=true;
    if(!std::isfinite(o.distance)||o.distance<=0||o.distance>.3||!std::isfinite(o.minHeight)||o.minHeight<1||!std::isfinite(o.minLength)||o.minLength<2) {
        report.error="無效牆面參數";return report;
    }
    std::map<Key,Patch> patches;
    for(const auto& p:points) {
        if(!std::isfinite(p.x)||!std::isfinite(p.y)||!std::isfinite(p.z)||std::abs(double(p.x))>1e12||std::abs(double(p.y))>1e12){report.error="牆面座標無效";return report;}
        if(p.z>=.2)patches[{static_cast<long long>(std::floor(p.x)),static_cast<long long>(std::floor(p.y)),static_cast<long long>(std::floor(p.z/1.5))}].add(p);
    }
    std::vector<Seed> seeds;
    for(const auto& entry:patches) {
        const auto& p=entry.second;if(p.count<15||p.z1-p.z0<.7)continue;
        Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> eig(p.m2/double(p.count));
        if(eig.info()!=Eigen::Success||eig.eigenvalues()[1]<.01||eig.eigenvalues()[0]>.01)continue;
        auto normal=eig.eigenvectors().col(0).eval();if(!vertical(normal))continue;
        seeds.push_back({p,normal});
    }
    report.seedPatches=seeds.size();
    std::vector<unsigned char> used(seeds.size());
    std::mt19937 rng(71423);
    // 從局部法向產生平面假說，避免三個料面點意外擬合成直立平面。
    // Hypotheses come from local planar normals, avoiding accidental vertical fits through pile points.
    for(int wall=0;wall<24;++wall) {
        std::vector<size_t> available;for(size_t i=0;i<seeds.size();++i)if(!used[i])available.push_back(i);
        if(available.size()<6)break;
        std::shuffle(available.begin(),available.end(),rng);
        std::vector<size_t> best;
        for(size_t trial=0;trial<std::min<size_t>(256,available.size());++trial) {
            const auto& s=seeds[available[trial]];
            for(int variant=0;variant<2;++variant) {
                Eigen::Vector3d hypothesis=s.normal;
                // 局部牆片的法向傾角容易受邊緣混點影響；增加地面正交的假說以整合上下牆片。
                // Also test a ground-orthogonal hypothesis to bridge noisy local normal tilts.
                if(variant){hypothesis.z()=0;hypothesis.normalize();}
                double d=-hypothesis.dot(s.patch.mean);std::vector<size_t> inliers;
                for(size_t i:available)if(std::abs(hypothesis.dot(seeds[i].normal))>.985&&std::abs(hypothesis.dot(seeds[i].patch.mean)+d)<=o.distance)inliers.push_back(i);
                if(inliers.size()>best.size())best=std::move(inliers);
            }
        }
        if(best.size()<6)break;
        Eigen::Vector3d mean=Eigen::Vector3d::Zero();size_t count=0;
        for(size_t i:best){mean+=seeds[i].patch.mean*double(seeds[i].patch.count);count+=seeds[i].patch.count;}
        mean/=double(count);Eigen::Matrix3d cov=Eigen::Matrix3d::Zero();
        for(size_t i:best){const auto& p=seeds[i].patch;auto delta=(p.mean-mean).eval();cov+=p.m2+double(p.count)*delta*delta.transpose();}
        Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> eig(cov/double(count));
        auto normal=eig.eigenvectors().col(0).eval();double d=-normal.dot(mean),xy=std::hypot(normal.x(),normal.y());
        if(!vertical(normal)||eig.eigenvalues()[0]>.0144){for(size_t i:best)used[i]=1;continue;}
        std::map<long long,std::vector<size_t>> bins;
        for(size_t i:best) {
            used[i]=1;
            if(std::abs(normal.dot(seeds[i].patch.mean)+d)>o.distance)continue;
            double t=(-normal.y()*seeds[i].patch.mean.x()+normal.x()*seeds[i].patch.mean.y())/xy;
            bins[static_cast<long long>(std::floor(t))].push_back(i);
        }
        // 只保留連續且夠長的實測支撐；不把共平面但相距甚遠的物體串成無限牆。
        // Require long contiguous measured support; never span distant coplanar objects.
        std::vector<std::pair<long long,std::vector<size_t>>> run;
        /**
         * @cond LOCAL_CALLBACKS
         * @brief 提交達到長度及高度門檻的連續牆段，清空暫存。 / Commit a wall run meeting length/height thresholds and clear its buffer.
         * @par 輸入與捕獲 / Input and captures
         * 無顯式參數；捕獲值提供目前函數作用域的設定與狀態。 / No explicit parameters; captures provide settings and state from the enclosing scope.
         * @par 輸出與副作用 / Output and effects
         * 無回傳值；依上述功能更新捕獲的容器、狀態或繪圖輸出。 / No return value; updates captured containers, state or rendering as described above.
         * @endcond
         */
        auto finish=[&] {
            if(run.empty())return;
            double length=double(run.back().first-run.front().first+1);
            double bottom=1e300,top=-1e300;
            for(const auto& bin:run)for(size_t i:bin.second){bottom=std::min(bottom,seeds[i].patch.z0);top=std::max(top,seeds[i].patch.z1);}
            if(length>=o.minLength&&run.size()>=6&&top-bottom>=o.minHeight) {
                ++report.wallCount;
                double referenceZ=(bottom+top)/2;
                /**
                 * @cond LOCAL_CALLBACKS
                 * @brief 在參考高度計算牆線端點。 / Compute a wall endpoint at the reference height.
                 * @param[in] t 牆面切向座標（m）。 / Wall tangent coordinate (m).
                 * @par 輸入與捕獲 / Input and captures
                 * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
                 * @return 端點 XY（m）。 / Endpoint XY (m).
                 * @endcond
                 */
                auto endpoint=[&](double t){double offset=-(d+normal.z()*referenceZ)/xy;return Eigen::Vector2d((normal.x()*offset-normal.y()*t)/xy,(normal.y()*offset+normal.x()*t)/xy);};
                auto first=endpoint(double(run.front().first)-.5),last=endpoint(double(run.back().first)+1.5);
                report.runs.push_back({{first.x(),first.y(),last.x(),last.y()},bottom-.1,top+.1});
                for(const auto& bin:run) {
                    double z0=1e300,z1=-1e300;
                    for(size_t i:bin.second){z0=std::min(z0,seeds[i].patch.z0);z1=std::max(z1,seeds[i].patch.z1);}
                    WallStrip strip{{normal.x(),normal.y(),normal.z(),d},double(bin.first)-.5,double(bin.first)+1.5,z0-.1,z1+.1};
                    appendStrip(report,strip);
                }
            }
            run.clear();
        };
        for(const auto& bin:bins){if(!run.empty()&&bin.first-run.back().first>2)finish();run.push_back(bin);}finish();
    }
    const size_t before=points.size();
    points.erase(std::remove_if(points.begin(),points.end(),
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 判斷量測點是否應按有限牆片移除。 / Test whether an observation should be removed by finite-wall geometry.
     * @param[in] p 輸入點或點雲（m）。 / Input point or point cloud (m).
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 命中牆片時為 true。 / True for a wall-strip hit.
     * @endcond
     */
    [&](const Point& p){return report.isWallPoint(p,o.distance);}),points.end());
    refineContacts(points,report);
    if(report.contactFragments)points.erase(std::remove_if(points.begin(),points.end(),
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 判斷量測點是否應按有限牆片移除。 / Test whether an observation should be removed by finite-wall geometry.
     * @param[in] p 輸入點或點雲（m）。 / Input point or point cloud (m).
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 命中牆片時為 true。 / True for a wall-strip hit.
     * @endcond
     */
    [&](const Point& p){return report.isWallPoint(p,o.distance);}),points.end());
    report.removedCount=before-points.size();return report;
}

/**
 * @cond IMPLEMENTATION_NOTES
 * @brief 用局部實測垂直薄片精修推估牆旁的殘牆。 / Refine residual walls near inferred segments using observed vertical patches.
 * @param[in,out] points 原地刪除由局部幾何確認的殘牆點。 / Residual wall points confirmed by local geometry are removed in place.
 * @param[in,out] report 新增實測支撐牆片並更新接觸與刪除統計。 / Add observed strips and update contact and removal statistics.
 * @par 輸出與副作用 / Output and effects
 * 無回傳值；輸出為上述原地資料更新或物件／繪圖狀態變更。 / No return value; output is the in-place data or object/rendering state update described above.
 * @endcond
 */
void refineInferredWallContacts(std::vector<Point>& points,WallReport& report) {
    if(!report.inferredCount)return;
    size_t fragments=report.contactFragments;
    refineContacts(points,report,true);
    if(fragments==report.contactFragments)return;
    size_t before=points.size();
    points.erase(std::remove_if(points.begin(),points.end(),
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 判斷量測點是否應按有限牆片移除。 / Test whether an observation should be removed by finite-wall geometry.
     * @param[in] p 輸入點或點雲（m）。 / Input point or point cloud (m).
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 命中牆片時為 true。 / True for a wall-strip hit.
     * @endcond
     */
    [&](const Point& p){return report.isWallPoint(p);}),points.end());
    report.removedCount+=before-points.size();
}
