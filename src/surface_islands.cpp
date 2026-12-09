/** @file surface_islands.cpp
 * @brief 恢復封閉補償小洞內的原始料面片。 / Restore observed surface fragments in enclosed completion holes.
 */
#include "roi.h"
#include "completion.h"
#include "walls.h"
#include "objects.h"
#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <vector>

/** @cond IMPLEMENTATION_NOTES
 * @brief 以封閉域、局部斜面及周圍高度核對微小實測片。 / Validate measured fragments using enclosure, local planes and surrounding heights.
 * @param[in] points 完整來源量測。 / Full observations.
 * @param[in,out] roi 寫入原始點成員與更新統計。 / Receives original point memberships and refreshed statistics.
 * @param[in] completion 凍結的有效補償曲面。 / Frozen valid completion.
 * @param[in] walls 有限牆限制，可為空。 / Optional finite walls.
 * @param[in] keepHeight 最低保留高度（m）。 / Minimum retained height (m).
 * @return 新恢復的原始點數。 / Newly restored observation count.
 * @endcond
 */
size_t recoverMeasuredSurfaceIslands(const std::vector<Point>& points,RoiResult& roi,const CompletionResult& completion,const WallReport* walls,double keepHeight) {
    if(!roi.valid||!completion.valid||(completion.local.empty()&&completion.model.empty()))return 0;
    constexpr double step=.25;
    double x0=std::min(double(roi.low.x),double(completion.low.x))-1,y0=std::min(double(roi.low.y),double(completion.low.y))-1;
    double x1=std::max(double(roi.high.x),double(completion.high.x))+1,y1=std::max(double(roi.high.y),double(completion.high.y))+1;
    if(!std::isfinite(x0)||!std::isfinite(x1)||!std::isfinite(y0)||!std::isfinite(y1)||x1<x0||y1<y0)return 0;
    if((x1-x0)/step>4000000||(y1-y0)/step>4000000)return 0;
    x0=std::floor(x0/step)*step;y0=std::floor(y0/step)*step;
    size_t w=size_t(std::ceil((x1-x0)/step))+1,h=size_t(std::ceil((y1-y0)/step))+1;
    if(!w||!h||w>4000000/h)return 0;
    const size_t n=w*h;
    /** @cond LOCAL_CALLBACKS
     * @brief 將有限 XY 轉為恢復格索引。 / Map finite XY to a recovery grid slot.
     * @param[in] x 地面歸零 X（m）。 / Ground-aligned X (m).
     * @param[in] y 地面歸零 Y（m）。 / Ground-aligned Y (m).
     * @return 域內索引，域外為 -1。 / Slot or -1 outside the domain.
     * @endcond */
    auto index=[&](double x,double y){double ix=std::floor((x-x0)/step),iy=std::floor((y-y0)/step);return ix>=0&&iy>=0&&ix<double(w)&&iy<double(h)?int(size_t(iy)*w+size_t(ix)):-1;};
    std::vector<unsigned char> occupied(n),blocked(n),outside(n);
    std::vector<double> height(n),count(n);
    for(const auto* group:{&completion.local,&completion.model,&points})for(const auto& p:*group) {
        int j=index(p.x,p.y);if(j<0)continue;size_t i=size_t(j);
        if(group==&points){if(p.z<.25){blocked[i]=1;continue;}if(p.z<keepHeight||!roi.contains(p))continue;}
        occupied[i]=1;height[i]+=p.z;++count[i];
    }
    for(size_t i=0;i<n;++i){double x=x0+(i%w+.5)*step,y=y0+(i/w+.5)*step;
        if(roi.excludesNeighbor(x,y)||(roi.objects&&roi.objects->blocksXY(x,y))||(walls&&walls->blocksXY(x,y,step)))blocked[i]=1;
        if(count[i])height[i]/=count[i];
    }
    std::vector<size_t> queue;
    for(size_t i=0;i<n;++i)if(!occupied[i]&&(i<w||i>=n-w||i%w==0||i%w+1==w)){outside[i]=1;queue.push_back(i);}
    for(size_t k=0;k<queue.size();++k){size_t i=queue[k];for(size_t j:{i%w?i-1:n,i%w+1<w?i+1:n,i>=w?i-w:n,i+w<n?i+w:n})
        if(j<n&&!occupied[j]&&!outside[j]){outside[j]=1;queue.push_back(j);}}
    std::vector<int> label(n);int next=0;
    std::vector<std::vector<size_t>> groups(1);
    for(size_t start=0;start<n;++start)if(!occupied[start]&&!outside[start]&&!label[start]) {
        ++next;queue={start};label[start]=next;
        for(size_t k=0;k<queue.size();++k){size_t i=queue[k];for(size_t j:{i%w?i-1:n,i%w+1<w?i+1:n,i>=w?i-w:n,i+w<n?i+w:n})
            if(j<n&&!occupied[j]&&!outside[j]&&!label[j]){label[j]=next;queue.push_back(j);}}
        groups.emplace_back();if(queue.size()*step*step>25)for(size_t i:queue)label[i]=-1;
    }
    for(size_t k=0;k<points.size();++k){const auto& p=points[k];int j=index(p.x,p.y);
        if(j<0||blocked[size_t(j)]||label[size_t(j)]<=0||p.z<std::max(.25,keepHeight)||roi.contains(p)||roi.excludesNeighbor(p.x,p.y)||(roi.objects&&roi.objects->blocksXY(p.x,p.y)))continue;
        if(walls&&(walls->isWallPoint(p)||walls->blocksSurface(roi.supportX,roi.supportY,p)))continue;
        groups[size_t(label[size_t(j)])].push_back(k);
    }
    size_t restored=0;
    for(const auto& group:groups) {
        if(group.size()<6||group.size()>10000)continue;
        for(size_t k:group){const auto& p=points[k];Eigen::Matrix3d matrix=Eigen::Matrix3d::Zero();Eigen::Vector3d rhs=Eigen::Vector3d::Zero();size_t support=0;
            for(size_t j:group){const auto& q=points[j];double dx=q.x-p.x,dy=q.y-p.y;if(dx*dx+dy*dy>.75*.75)continue;
                Eigen::Vector3d row(dx,dy,1);matrix+=row*row.transpose();rhs+=row*q.z;++support;
            }
            if(support<6)continue;
            Eigen::Matrix2d xy=(matrix.topLeftCorner<2,2>()-matrix.topRightCorner<2,1>()*matrix.bottomLeftCorner<1,2>()/double(support))/double(support);
            Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> eig(xy);if(eig.info()!=Eigen::Success||eig.eigenvalues()[0]<.0005)continue;
            std::vector<double> zs;
            for(size_t j:group){const auto& q=points[j];double dx=q.x-p.x,dy=q.y-p.y;if(dx*dx+dy*dy<=.75*.75)zs.push_back(q.z);}
            std::nth_element(zs.begin(),zs.begin()+zs.size()/2,zs.end());
            Eigen::Vector3d plane(0,0,zs[zs.size()/2]);
            // 穩健擬合，少數多路徑點不能連帶刪掉真正的小片。 / Robust fitting protects real fragments beside minority stray returns.
            for(int iteration=0;iteration<8;++iteration){matrix.setZero();rhs.setZero();
                for(size_t j:group){const auto& q=points[j];double dx=q.x-p.x,dy=q.y-p.y;if(dx*dx+dy*dy>.75*.75)continue;
                    Eigen::Vector3d row(dx,dy,1);double residual=std::abs(plane.dot(row)-q.z),weight=.1/std::max(.1,residual);
                    matrix+=weight*row*row.transpose();rhs+=weight*row*q.z;
                }
                plane=matrix.ldlt().solve(rhs);if(!plane.allFinite())break;
            }
            if(!plane.allFinite()||plane.head<2>().norm()>2.5||std::abs(plane.z()-p.z)>.25)continue;
            double squared=0;size_t inliers=0;Eigen::Matrix3d inlierMatrix=Eigen::Matrix3d::Zero();
            for(size_t j:group){const auto& q=points[j];double dx=q.x-p.x,dy=q.y-p.y;if(dx*dx+dy*dy>.75*.75)continue;
                Eigen::Vector3d row(dx,dy,1);double error=plane.dot(row)-q.z;
                if(std::abs(error)<=.25){squared+=error*error;++inliers;inlierMatrix+=row*row.transpose();}
            }
            if(inliers<6||inliers*100<support*65||squared/double(inliers)>.15*.15)continue;
            Eigen::Matrix2d inlierXY=(inlierMatrix.topLeftCorner<2,2>()-inlierMatrix.topRightCorner<2,1>()*inlierMatrix.bottomLeftCorner<1,2>()/double(inliers))/double(inliers);
            Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> inlierEig(inlierXY);if(inlierEig.info()!=Eigen::Success||inlierEig.eigenvalues()[0]<.0005)continue;
            int seen=0,consistent=0;int center=index(p.x,p.y);int cx=center%int(w),cy=center/int(w);
            for(const auto& direction:{std::pair<int,int>{1,0},{1,1},{0,1},{-1,1},{-1,0},{-1,-1},{0,-1},{1,-1}})for(int r=1;r<=8;++r){
                int x=cx+direction.first*r,y=cy+direction.second*r;if(x<0||y<0||x>=int(w)||y>=int(h))break;
                size_t i=size_t(y)*w+size_t(x);if(blocked[i])break;if(!occupied[i])continue;
                ++seen;double predicted=plane.dot(Eigen::Vector3d(x0+(x+.5)*step-p.x,y0+(y+.5)*step-p.y,1));consistent+=std::abs(predicted-height[i])<=.6;break;
            }
            if(seen<3||consistent*4<seen*3)continue;
            if(roi.islandPoints.insert({p.x,p.y,p.z}).second){++restored;roi.islandFootprint.insert({int64_t(std::floor(p.x/.1)),int64_t(std::floor(p.y/.1))});}
        }
    }
    if(restored)refreshRoiStatistics(points,roi,keepHeight);
    return restored;
}
