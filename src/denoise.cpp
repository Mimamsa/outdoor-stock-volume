/**
 * @file denoise.cpp
 * @brief 體素連通群與局部表面去雜點。 / Voxel-component and local-surface denoising.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#include "cloud.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <stdexcept>
#include <unordered_map>
#include <Eigen/Dense>

namespace {
using Key=std::array<int64_t,3>;
/** @brief 三維整數格索引雜湊器。 / Hash functor for 3-D integer cell keys. */
struct Hash {
    /**
     * @brief 混合三維整數格座標的雜湊值。 / Hash a three-dimensional integer cell key.
     * @param[in] k 三軸整數格索引。 / Three-axis integer cell indices.
     * @return 雜湊值，不保證唯一。 / Hash value, not guaranteed unique.
     */
    size_t operator()(const Key& k)const{size_t h=0;for(auto v:k)h^=std::hash<int64_t>{}(v)+0x9e3779b9+(h<<6)+(h>>2);return h;}};
/**
 * @brief 以 nth_element 取得次序統計量，不修改呼叫端資料。 / Obtain an order statistic using nth_element without modifying caller data.
 * @param[in] values 數值副本，允許在函數內重排。 / Value copy, reordered internally.
 * @pre values 非空。 / values must be nonempty.
 * @return 中位數；輸入必須非空。 / Median; input must be nonempty.
 */
double median(std::vector<double> values) {
    const size_t n=values.size(),mid=n/2;
    std::nth_element(values.begin(),values.begin()+mid,values.end());
    double value=values[mid];
    if(n%2==0)value=(value+*std::max_element(values.begin(),values.begin()+mid))/2;
    return value;
}
// Frozen-input, one-sided test: never smooth or move measurements. A robust
// height field is appropriate only after ground normalization and wall removal.
/**
 * @brief 利用穩健局部平面移除高於連續料面的稀疏離群點。 / Remove sparse elevated outliers using robust local surface planes.
 * @param[in,out] points 地面歸零體素點；原地刪點，保留點不移動。 / Ground-aligned voxel points, filtered in place without moving survivors.
 * @return 移除點數。 / Number of removed points.
 */
size_t removeUnsupportedSurfacePoints(std::vector<Point>& points) {
    constexpr double radius=.5;
    std::unordered_map<Key,std::vector<size_t>,Hash> bins;
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 將點座標轉為鄰域搜尋格索引。 / Convert point coordinates to neighborhood-search cell indices.
     * @param[in] p 輸入點或點雲（m）。 / Input point or point cloud (m).
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 整數格索引；過大或非有限座標可能拋出例外。 / Integer cell key; unsupported coordinates may throw.
     * @endcond
     */
    auto keyOf=[](const Point& p){return Key{int64_t(std::floor(p.x/radius)),int64_t(std::floor(p.y/radius)),0};};
    for(size_t i=0;i<points.size();++i)bins[keyOf(points[i])].push_back(i);
    std::vector<unsigned char> remove(points.size());
    for(size_t i=0;i<points.size();++i) {
        const auto& p=points[i];auto key=keyOf(p);
        std::vector<Eigen::Vector3d> rows;std::vector<double> heights;
        for(int x=-1;x<=1;++x)for(int y=-1;y<=1;++y) {
            auto it=bins.find({key[0]+x,key[1]+y,0});if(it==bins.end())continue;
            for(auto j:it->second)if(j!=i) {
                const auto& q=points[j];double dx=double(q.x)-p.x,dy=double(q.y)-p.y;
                if(dx*dx+dy*dy<=radius*radius){rows.emplace_back(dx,dy,1);heights.push_back(double(q.z)-p.z);}
            }
        }
        if(rows.size()<12)continue;
        Eigen::Vector3d fit(0,0,median(heights));
        std::vector<double> residual(rows.size()),deviation(rows.size());bool solved=true;
        for(int iteration=0;iteration<6;++iteration) {
            for(size_t j=0;j<rows.size();++j)residual[j]=heights[j]-rows[j].dot(fit);
            double center=median(residual);
            for(size_t j=0;j<rows.size();++j)deviation[j]=std::abs(residual[j]-center);
            double scale=std::max(.025,1.4826*median(deviation));
            Eigen::Matrix3d system=Eigen::Matrix3d::Zero();Eigen::Vector3d rhs=Eigen::Vector3d::Zero();
            for(size_t j=0;j<rows.size();++j) {
                double weight=std::min(1.,1.5*scale/std::max(std::abs(residual[j]),1e-12));
                system+=weight*rows[j]*rows[j].transpose();rhs+=weight*rows[j]*heights[j];
            }
            Eigen::LDLT<Eigen::Matrix3d> solver(system);
            if(!solver.isPositive()||solver.vectorD().minCoeff()<1e-9){solved=false;break;}
            fit=solver.solve(rhs);
        }
        if(!solved||!fit.allFinite()||fit.head<2>().norm()>2.)continue;
        for(size_t j=0;j<rows.size();++j)residual[j]=heights[j]-rows[j].dot(fit);
        double center=median(residual);
        for(size_t j=0;j<rows.size();++j)deviation[j]=std::abs(residual[j]-center);
        double spread=1.4826*median(deviation);
        if(-fit.z()<=std::max(.12,4*spread))continue;
        size_t inliers=0;Eigen::Matrix2d support=Eigen::Matrix2d::Zero();Eigen::Vector2d sum=Eigen::Vector2d::Zero();
        for(size_t j=0;j<rows.size();++j)if(std::abs(residual[j])<=std::max(.06,3*spread)) {
            ++inliers;support+=rows[j].head<2>()*rows[j].head<2>().transpose();sum+=rows[j].head<2>();
        }
        if(inliers<12||double(inliers)<.65*rows.size())continue;
        const Eigen::Vector2d mean=sum/double(inliers);
        Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> eigen(support/double(inliers)-mean*mean.transpose());
        if(eigen.eigenvalues().minCoeff()<.008)continue; // Reject line-like/insufficient XY support.
        remove[i]=1;
    }
    size_t kept=0;
    for(size_t i=0;i<points.size();++i)if(!remove[i])points[kept++]=points[i];
    const size_t removed=points.size()-kept;points.resize(kept);return removed;
}
}
/**
 * @cond IMPLEMENTATION_NOTES
 * @brief 去除小型離散連通群及無表面支撐的高處雜點。 / Remove small detached components and unsupported elevated surface outliers.
 * @param[in,out] points 體素化點雲；表面檢查需要地面歸零，保留點不移動。 / Voxelized points; surface checks require ground alignment, survivors stay fixed.
 * @param[in] o 此階段設定；長度為公尺，角度另註。 / Stage options; lengths in meters unless otherwise specified.
 * @return 實際執行狀態、刪除數及略過原因。 / Execution status, removal counts and skip reason.
 * @endcond
 */
ComponentDenoiseReport removeSmallDisconnectedComponents(std::vector<Point>& points,const DenoiseOptions& o) {
    ComponentDenoiseReport report;
    if(!o.enabled||!o.componentFilter)return report;
    report.attempted=true;
    if(!std::isfinite(o.componentRadius)||o.componentRadius<.1||o.componentRadius>1||!o.minComponentVoxels||o.minComponentVoxels>10000||!std::isfinite(o.maxComponentExtent)||o.maxComponentExtent<=0||o.maxComponentExtent>10)
        throw std::runtime_error("Invalid voxel component denoise settings");
    if(points.empty()){report.message="沒有體素點，略過小群檢查";return report;}
    const size_t n=points.size(),none=std::numeric_limits<size_t>::max();
    std::vector<size_t> parent(n),size(n,1),next(n,none);std::iota(parent.begin(),parent.end(),0);
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 以路徑壓縮尋找連通群代表。 / Find a connected-component representative with path compression.
     * @param[in] i 有效格網或連通群索引。 / Valid grid or component index.
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 代表索引；同步壓縮 parent 路徑。 / Representative index; parent paths are compressed.
     * @endcond
     */
    auto root=[&](size_t i){while(parent[i]!=i){parent[i]=parent[parent[i]];i=parent[i];}return i;};
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 將點座標轉為鄰域搜尋格索引。 / Convert point coordinates to neighborhood-search cell indices.
     * @param[in] p 輸入點或點雲（m）。 / Input point or point cloud (m).
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 整數格索引；過大或非有限座標可能拋出例外。 / Integer cell key; unsupported coordinates may throw.
     * @endcond
     */
    auto keyOf=[&](const Point& p){Key k;double xyz[]{p.x,p.y,p.z};for(int a=0;a<3;++a){if(!std::isfinite(xyz[a])||std::abs(xyz[a])>1e15)throw std::runtime_error("Unsupported component denoise coordinate");k[a]=int64_t(std::floor(xyz[a]/o.componentRadius));}return k;};
    std::unordered_map<Key,size_t,Hash> heads;heads.reserve(n);
    const double radius2=o.componentRadius*o.componentRadius;
    for(size_t i=0;i<n;++i){const auto& p=points[i];auto key=keyOf(p);
        // Only earlier points are indexed: every qualifying edge is visited once.
        for(int x=-1;x<=1;++x)for(int y=-1;y<=1;++y)for(int z=-1;z<=1;++z){auto it=heads.find({key[0]+x,key[1]+y,key[2]+z});if(it==heads.end())continue;
            for(size_t j=it->second;j!=none;j=next[j]){const auto& q=points[j];double dx=double(p.x)-q.x,dy=double(p.y)-q.y,dz=double(p.z)-q.z;if(dx*dx+dy*dy+dz*dz>radius2)continue;
                size_t a=root(i),b=root(j);if(a==b)continue;if(size[a]<size[b])std::swap(a,b);parent[b]=a;size[a]+=size[b];}
        }
        auto it=heads.emplace(key,none).first;next[i]=it->second;it->second=i;
    }
    std::vector<Point> low(n),high(n);std::vector<unsigned char> initialized(n),remove(n);
    bool supportedScene=false;
    for(size_t i=0;i<n;++i){size_t r=root(i);if(!initialized[r]){initialized[r]=1;low[r]=high[r]=points[i];++report.components;}
        const auto& p=points[i];low[r]={std::min(low[r].x,p.x),std::min(low[r].y,p.y),std::min(low[r].z,p.z)};high[r]={std::max(high[r].x,p.x),std::max(high[r].y,p.y),std::max(high[r].z,p.z)};
        if(size[r]>=o.minComponentVoxels)supportedScene=true;
    }
    // Do not erase all geometry from tiny/unsupported fixtures or scans.
    if(!supportedScene){report.message="沒有足夠大的連續表面，保留小型場景";return report;}
    report.applied=true;
    for(size_t r=0;r<n;++r)if(initialized[r]&&size[r]<o.minComponentVoxels){double extent=std::max({double(high[r].x)-low[r].x,double(high[r].y)-low[r].y,double(high[r].z)-low[r].z});
        if(extent<=o.maxComponentExtent){remove[r]=1;++report.removedComponents;}
    }
    size_t retained=0;for(size_t i=0;i<n;++i)if(!remove[root(i)])points[retained++]=points[i];report.removedCount=n-retained;points.resize(retained);
    if(o.surfaceFilter){report.surfaceRemovedCount=removeUnsupportedSurfacePoints(points);report.removedCount+=report.surfaceRemovedCount;}
    return report;
}
