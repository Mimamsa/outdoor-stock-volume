/** @file sparse_constraints.cpp
 * @brief 以穩健局部平面恢復稀疏量測並補密占用格。 / Restore sparse measurements and densify occupied cells using robust local planes.
 */
#include "sparse_constraints.h"
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <algorithm>
#include <cmath>
#include <map>
#include <set>

namespace {
using Key=std::pair<long long,long long>;
/** @brief 有限 XY 格鍵。 / Finite XY cell key.
 * @param[in] p 點座標（m）。 / Point coordinates (m).
 * @param[in] step 格距（m）。 / Grid spacing (m).
 * @return 向下取整的 XY 格鍵。 / Floored XY cell key.
 */
Key key(const Point& p,double step){return {static_cast<long long>(std::floor(p.x/step)),static_cast<long long>(std::floor(p.y/step))};}
}

/** @cond IMPLEMENTATION_NOTES
 * @brief 從最終凍結高度場修復封閉細格孔洞。 / Repair enclosed fine-grid holes from the final frozen height field.
 * @param[in] points 完整量測。 / Full observations.
 * @param[in] roi 有效量測成員。 / Valid measured memberships.
 * @param[in,out] result 附加補點及統計。 / Receives points and statistics.
 * @param[in] accept 幾何與有效域限制。 / Geometry and domain checks.
 * @par 輸出 / Output
 * 無回傳值，既有量測與模型點皆不改動。 / No return value; existing measured and model points remain unchanged.
 * @endcond */
void completeEnclosedSurfaceHoles(const std::vector<Point>& points,const RoiResult& roi,CompletionResult& result,
    const std::function<bool(const Point&)>& accept) {
    if(!roi.valid||(result.local.empty()&&result.model.empty()))return;
    constexpr double step=.1;
    double xmin=roi.low.x,ymin=roi.low.y,xmax=roi.high.x,ymax=roi.high.y;
    for(const auto* group:{&result.local,&result.model})for(const auto& p:*group){xmin=std::min(xmin,double(p.x));ymin=std::min(ymin,double(p.y));xmax=std::max(xmax,double(p.x));ymax=std::max(ymax,double(p.y));}
    double x0=std::floor(xmin/step)*step-2*step,y0=std::floor(ymin/step)*step-2*step;
    double wf=std::ceil((xmax-x0)/step)+3,hf=std::ceil((ymax-y0)/step)+3;
    if(!std::isfinite(wf)||!std::isfinite(hf)||wf<3||hf<3||wf*hf>4000000){
        if(!result.smallGapError.isEmpty())result.smallGapError+="；";
        result.smallGapError+="最終封閉孔洞格網超過 400 萬格上限，保留既有曲面";
        return;
    }
    size_t w=size_t(wf),h=size_t(hf),n=w*h;
    /** @cond LOCAL_CALLBACKS
     * @brief 查詢細格索引。 / Query a fine-grid index.
     * @param[in] p 點座標（m）。 / Point coordinates (m).
     * @return 域內索引或 -1。 / Index or -1 outside.
     * @endcond */
    auto index=[&](const Point& p){double x=std::floor((p.x-x0)/step),y=std::floor((p.y-y0)/step);return x>=0&&y>=0&&x<double(w)&&y<double(h)?int(size_t(y)*w+size_t(x)):-1;};
    /** @cond LOCAL_CALLBACKS
     * @brief 四鄰接，域外以總格數表示。 / Four neighbors using grid size as the outside sentinel.
     * @param[in] i 域內索引。 / Valid index.
     * @return 鄰格索引。 / Neighbor indices.
     * @endcond */
    auto neighbors=[&](size_t i){return std::array<size_t,4>{i%w?i-1:n,i%w+1<w?i+1:n,i>=w?i-w:n,i+w<n?i+w:n};};
    struct FineCell {double height=0,hiddenLow=1e300,hiddenHigh=-1e300;size_t count=0;bool ground=false;};
    std::vector<FineCell> cells(n);
    for(const auto* group:{&result.local,&result.model})for(const auto& p:*group){int j=index(p);if(j>=0){auto& c=cells[size_t(j)];c.height+=p.z;++c.count;}}
    for(const auto& p:points){int j=index(p);if(j<0)continue;auto& c=cells[size_t(j)];
        if(p.z<.25){c.ground=true;continue;}
        if(roi.contains(p)){if(c.count==0){c.height=p.z;c.count=1;}else c.height=std::max(c.height/double(c.count),double(p.z)),c.count=1;}
        else {c.hiddenLow=std::min(c.hiddenLow,double(p.z));c.hiddenHigh=std::max(c.hiddenHigh,double(p.z));}
    }
    for(auto& c:cells)if(c.count)c.height/=double(c.count);
    std::vector<unsigned char> seen(n);std::vector<size_t> queue;
    for(size_t i=0;i<n;++i)if(!cells[i].count&&(i<w||i>=n-w||i%w==0||i%w+1==w)){seen[i]=1;queue.push_back(i);}
    for(size_t k=0;k<queue.size();++k)for(size_t j:neighbors(queue[k]))if(j<n&&!cells[j].count&&!seen[j]){seen[j]=1;queue.push_back(j);}
    std::vector<int> unknown(n,-1);
    for(size_t start=0;start<n;++start)if(!seen[start]&&!cells[start].count){queue={start};seen[start]=1;
        for(size_t k=0;k<queue.size();++k)for(size_t j:neighbors(queue[k]))if(j<n&&!cells[j].count&&!seen[j]){seen[j]=1;queue.push_back(j);}
        if(queue.size()>2500)continue; // 25 m²，只補封閉小孔。 / Enclosed holes up to 25 m² only.
        bool valid=true;double low=1e300,high=-1e300;
        for(size_t i:queue){if(cells[i].ground||cells[i].hiddenHigh-cells[i].hiddenLow>.6){valid=false;break;}
            for(size_t j:neighbors(i))if(j<n&&cells[j].count){low=std::min(low,cells[j].height);high=std::max(high,cells[j].height);}}
        if(!valid||low>high)continue;
        for(size_t k=0;k<queue.size();++k)unknown[queue[k]]=int(k);
        std::vector<Eigen::Triplet<double>> entries;Eigen::VectorXd rhs=Eigen::VectorXd::Zero(queue.size());
        for(size_t k=0;k<queue.size();++k){size_t i=queue[k];entries.emplace_back(int(k),int(k),4.);
            for(size_t j:neighbors(i)){if(j>=n){valid=false;break;}if(unknown[j]>=0)entries.emplace_back(int(k),unknown[j],-1.);else rhs[int(k)]+=cells[j].height;}}
        Eigen::SparseMatrix<double> matrix(queue.size(),queue.size());matrix.setFromTriplets(entries.begin(),entries.end());
        Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> solver;solver.compute(matrix);
        Eigen::VectorXd heights;if(solver.info()==Eigen::Success)heights=solver.solve(rhs);else valid=false;
        if(solver.info()!=Eigen::Success||!heights.allFinite())valid=false;
        std::vector<Point> patch;
        if(valid)for(size_t k=0;k<queue.size();++k){size_t i=queue[k];double z=heights[int(k)];Point p{float(x0+(i%w+.5)*step),float(y0+(i/w+.5)*step),float(z)};
            if(z<.25||!accept(p)||(cells[i].hiddenLow<1e299&&(z<cells[i].hiddenLow-.6||z>cells[i].hiddenHigh+.6))){valid=false;break;}
            for(size_t j:neighbors(i)){double adjacent=unknown[j]>=0?heights[unknown[j]]:cells[j].height;
                // 邊界量測有粒料粗糙度；僅邊界容許 0.15 m 殘差，洞內仍遵守坡度上限。
                // Allow 0.15 m of boundary roughness only; interior slopes retain the strict limit.
                double allowance=unknown[j]>=0?0.:.15;
                if(std::abs(z-adjacent)>2.5*step+allowance){valid=false;break;}}
            if(!valid)break;
            patch.push_back(p);
        }
        for(size_t i:queue)unknown[i]=-1;
        if(!valid)continue;
        // 不回寫 cells，新補點不能包住下一個洞或改變後續支點。 / Do not write cells: fills cannot enclose or seed later holes.
        ++result.finalHolePatches;
        for(const auto& p:patch){result.model.push_back(p);result.modelHeightRange.push_back({float(low),float(high)});++result.finalHolePoints;}
    }
}

/** @cond IMPLEMENTATION_NOTES
 * @brief 在凍結曲面支撐下恢復稀疏點並局部補密。 / Restore and densify sparse observations against a frozen surface.
 * @param[in] points 原始量測。 / Observations.
 * @param[in,out] roi 新增精確成員。 / Added exact memberships.
 * @param[in,out] result 附加補點及量測名單。 / Appended estimates and observation identities.
 * @param[in] spacing 粗格距（m）。 / Coarse spacing (m).
 * @param[in] supported 有效域檢查。 / Domain check.
 * @param[in] accept 補點檢查。 / Estimate check.
 * @par 輸出 / Output
 * 無回傳值，更新 roi 與 result。 / No return value; updates roi and result.
 * @endcond */
void constrainSparseSurface(const std::vector<Point>& points,RoiResult& roi,CompletionResult& result,double spacing,
    const std::function<bool(const Point&)>& supported,const std::function<bool(const Point&)>& accept) {
    if(!roi.valid||!std::isfinite(spacing)||spacing<.15||spacing>1)return;
    std::map<Key,std::vector<size_t>> cells,buckets;
    std::map<Key,std::pair<double,size_t>> reference;
    std::set<Key> occupied,ground;
    for(size_t i=0;i<points.size();++i){const auto& p=points[i];
        if(!std::isfinite(p.x)||!std::isfinite(p.y)||!std::isfinite(p.z))continue;
        if(p.z<.25){ground.insert(key(p,.1));continue;}
        if(roi.contains(p)){occupied.insert(key(p,.1));auto& r=reference[key(p,spacing)];r.first+=p.z;++r.second;}
        if(supported(p)){cells[key(p,spacing)].push_back(i);buckets[key(p,1.)].push_back(i);}
    }
    for(const auto* group:{&result.local,&result.model})for(const auto& p:*group){occupied.insert(key(p,.1));auto& r=reference[key(p,spacing)];r.first+=p.z;++r.second;}
    // 所有局部擬合及鄰接高度均只讀取凍結輸入。 / Fits and neighboring heights read frozen inputs only.
    for(const auto& entry:cells){const auto& members=entry.second;
        bool omitted=false;for(size_t i:members)omitted|=!roi.contains(points[i]);
        if(members.size()>=6&&!omitted)continue;
        double x=(entry.first.first+.5)*spacing,y=(entry.first.second+.5)*spacing;
        Point center{float(x),float(y),points[members.front()].z};auto bucket=key(center,1.);
        std::vector<size_t> nearby;
        for(long long dx=-2;dx<=2;++dx)for(long long dy=-2;dy<=2;++dy){auto it=buckets.find({bucket.first+dx,bucket.second+dy});if(it==buckets.end())continue;
            // 均勻限量，避免密集鄰格壟斷及無界局部運算。 / Uniform caps bound work and prevent dense-cell domination.
            size_t stride=std::max(size_t(1),(it->second.size()+63)/64);
            for(size_t j=0;j<it->second.size();j+=stride){size_t i=it->second[j];double px=points[i].x-x,py=points[i].y-y;if(px*px+py*py<=1.25*1.25)nearby.push_back(i);}
        }
        if(nearby.size()<6)continue;
        Eigen::Matrix3d covariance=Eigen::Matrix3d::Zero();std::vector<double> heights;
        for(size_t i:nearby){const auto& p=points[i];Eigen::Vector3d row(p.x-x,p.y-y,1);covariance+=row*row.transpose();heights.push_back(p.z);}
        Eigen::Matrix2d xy=(covariance.topLeftCorner<2,2>()-covariance.topRightCorner<2,1>()*covariance.bottomLeftCorner<1,2>()/double(nearby.size()))/double(nearby.size());
        Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> eig(xy);if(eig.info()!=Eigen::Success||eig.eigenvalues()[0]<.0025)continue;
        std::nth_element(heights.begin(),heights.begin()+heights.size()/2,heights.end());Eigen::Vector3d plane(0,0,heights[heights.size()/2]);
        for(int iteration=0;iteration<8;++iteration){Eigen::Matrix3d m=Eigen::Matrix3d::Zero();Eigen::Vector3d rhs=Eigen::Vector3d::Zero();
            for(size_t i:nearby){const auto& p=points[i];Eigen::Vector3d row(p.x-x,p.y-y,1);double weight=.1/std::max(.1,std::abs(plane.dot(row)-p.z));m+=weight*row*row.transpose();rhs+=weight*row*p.z;}
            plane=m.ldlt().solve(rhs);if(!plane.allFinite())break;
        }
        if(!plane.allFinite()||plane.head<2>().norm()>2.5)continue;
        size_t inliers=0;double error=0;Eigen::Matrix3d inlierMatrix=Eigen::Matrix3d::Zero();Eigen::Vector3d inlierRhs=Eigen::Vector3d::Zero();
        for(size_t i:nearby){const auto& p=points[i];Eigen::Vector3d row(p.x-x,p.y-y,1);double e=plane.dot(row)-p.z;if(std::abs(e)<=.25){++inliers;error+=e*e;inlierMatrix+=row*row.transpose();inlierRhs+=row*p.z;}}
        if(inliers<6||inliers<.75*nearby.size()||std::sqrt(error/inliers)>.15)continue;
        Eigen::Matrix2d inlierXY=(inlierMatrix.topLeftCorner<2,2>()-inlierMatrix.topRightCorner<2,1>()*inlierMatrix.bottomLeftCorner<1,2>()/double(inliers))/double(inliers);
        Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> inlierEig(inlierXY);if(inlierEig.info()!=Eigen::Success||inlierEig.eigenvalues()[0]<.0025)continue;
        plane=inlierMatrix.ldlt().solve(inlierRhs);if(!plane.allFinite()||plane.head<2>().norm()>2.5)continue;
        size_t seen=0,agreed=0;
        for(auto direction:{Key{1,0},{1,1},{0,1},{-1,1},{-1,0},{-1,-1},{0,-1},{1,-1}})
            for(int r=1;r<=int(std::ceil(2./spacing));++r){Key k{entry.first.first+direction.first*r,entry.first.second+direction.second*r};
                Point probe{float((k.first+.5)*spacing),float((k.second+.5)*spacing),float(plane.dot(Eigen::Vector3d(direction.first*r*spacing,direction.second*r*spacing,1)))};
                if(!supported(probe))break;
                auto it=reference.find(k);if(it==reference.end())continue;
                ++seen;if(std::abs(it->second.first/it->second.second-probe.z)<=.6)++agreed;break;
            }
        if(seen<3||agreed<.75*seen)continue;
        bool accepted=false;
        for(size_t i:members){const auto& p=points[i];if(std::abs(plane.dot(Eigen::Vector3d(p.x-x,p.y-y,1))-p.z)>.25||ground.count(key(p,.1)))continue;
            accepted=true;
            if(!roi.contains(p)&&roi.islandPoints.insert({p.x,p.y,p.z}).second){roi.islandFootprint.insert({int64_t(std::floor(p.x/.1)),int64_t(std::floor(p.y/.1))});result.sparseMeasurements.push_back(p);}
        }
        if(!accepted)continue;
        ++result.sparseConstraintCells;
        long long x0=static_cast<long long>(std::floor(entry.first.first*spacing/.1)),y0=static_cast<long long>(std::floor(entry.first.second*spacing/.1));
        for(long long ix=x0;ix<=static_cast<long long>(std::ceil((entry.first.first+1)*spacing/.1));++ix)
            for(long long iy=y0;iy<=static_cast<long long>(std::ceil((entry.first.second+1)*spacing/.1));++iy){double px=(ix+.5)*.1,py=(iy+.5)*.1;
                if(px<entry.first.first*spacing||px>=(entry.first.first+1)*spacing||py<entry.first.second*spacing||py>=(entry.first.second+1)*spacing)continue;
                Key k{ix,iy};if(occupied.count(k)||ground.count(k))continue;
                double z=plane.dot(Eigen::Vector3d(px-x,py-y,1));Point p{float(px),float(py),float(z)};
                if(z<.25||!supported(p)||!accept(p))continue;
                result.model.push_back(p);result.modelHeightRange.push_back({float(z-.25),float(z+.25)});occupied.insert(k);++result.sparseFillPoints;
            }
    }
}
