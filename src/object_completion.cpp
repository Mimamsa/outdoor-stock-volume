/** @file object_completion.cpp
 * @brief 有界、凍結支點的物件遮擋背景重建。 / Bounded reconstruction of object-occluded backgrounds from frozen anchors.
 */
#include "object_completion.h"
#include "objects.h"
#include "roi.h"
#include "walls.h"
#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <map>
#include <set>

namespace {
using Key=std::pair<long long,long long>;
/** @brief 局部曲面支點與來源類別。 / Local surface anchor and provenance. */
struct Anchor {double x=0,y=0,z=0;bool ground=false;};
/** @brief 構建有限座標的 XY 格鍵。 / Build an XY cell key for finite coordinates.
 * @param[in] x X（m）。 / X (m).
 * @param[in] y Y（m）。 / Y (m).
 * @param[in] step 格距（m）。 / Spacing (m).
 * @return 向下取整的格鍵。 / Floored cell key.
 */
Key key(double x,double y,double step){return {static_cast<long long>(std::floor(x/step)),static_cast<long long>(std::floor(y/step))};}
}

/** @cond IMPLEMENTATION_NOTES
 * @brief 以周圍非物件點重建遮擋區，來源量測排除不變。 / Reconstruct occlusions using exterior nonobject support without changing source exclusions.
 * @param[in] points 完整量測。 / Full observations.
 * @param[in] roi 物件及鄰堆限制。 / Object and neighboring-pile constraints.
 * @param[in] walls 有限牆。 / Finite walls.
 * @param[in,out] result 新增背景模型及統計。 / Added background models and statistics.
 * @par 輸出 / Output
 * 無回傳值；求解失敗或不合格格不新增點。 / No return value; failed or invalid cells receive no estimates.
 * @endcond */
void completeObjectOcclusions(const std::vector<Point>& points,const RoiResult& roi,const WallReport* walls,CompletionResult& result) {
    if(!roi.valid||!roi.objects||roi.objects->candidates.empty()||roi.objects->excluded.empty())return;
    if(roi.objects->excluded.size()>20000){result.objectOcclusionError="物件遮擋超過 20,000 個 0.25 m 格，保留未知";return;}
    std::set<Key> objectBuckets,reach;
    for(const auto& k:roi.objects->excluded)objectBuckets.insert(key((k.first+.5)*roi.objects->cellSize,(k.second+.5)*roi.objects->cellSize,1.));
    for(const auto& k:objectBuckets){for(int dx=-5;dx<=5;++dx)for(int dy=-5;dy<=5;++dy)reach.insert({k.first+dx,k.second+dy});
        if(reach.size()>100000){result.objectOcclusionError="物件背景搜尋超過 100,000 個 1 m 格，保留未知";return;}}
    struct Cell {std::vector<std::array<float,3>> measured;double estimated=0,x=0,y=0;size_t count=0;};
    std::map<Key,Cell> cells;std::set<Key> occupied,knownGround;
    for(const auto& p:points){if(!std::isfinite(p.x)||!std::isfinite(p.y)||!std::isfinite(p.z))continue;
        if(!reach.count(key(p.x,p.y,1.)))continue;
        if(roi.objects->blocksXY(p.x,p.y)){if(p.z>=-.25&&p.z<.15)knownGround.insert(key(p.x,p.y,.1));continue;}
        if(roi.excludesNeighbor(p.x,p.y))continue;
        if(p.z>=.15&&roi.contains(p))occupied.insert(key(p.x,p.y,.1));
        // 高位量測只採保留料面；地面支撐允許在料堆 ROI 外，避免把車位誤補成高料堆。
        // Elevated support must belong to the retained pile; exterior ground prevents invented material at parking areas.
        if((p.z>=-.5&&p.z<.25)||roi.contains(p))cells[key(p.x,p.y,.25)].measured.push_back({p.z,p.x,p.y});
        if(cells.size()>200000){result.objectOcclusionError="物件背景支點超過 200,000 格，保留未知";return;}
    }
    for(const auto* group:{&result.local,&result.model})for(const auto& p:*group){if(!reach.count(key(p.x,p.y,1.)))continue;occupied.insert(key(p.x,p.y,.1));
        if(roi.objects->blocksXY(p.x,p.y)||roi.excludesNeighbor(p.x,p.y))continue;
        auto& c=cells[key(p.x,p.y,.25)];c.estimated+=p.z;c.x+=p.x;c.y+=p.y;++c.count;
        if(cells.size()>200000){result.objectOcclusionError="物件背景支點超過 200,000 格，保留未知";return;}
    }
    std::map<Key,std::vector<Anchor>> buckets;
    for(auto& entry:cells){auto& c=entry.second;Anchor a;
        // 高度及 XY 必須來自同一代表量測，不能把斜面高度移到格中心。
        // Keep representative XYZ together; moving a slope sample to a cell center biases its height.
        if(!c.measured.empty()){size_t k=c.measured.size()/2;std::nth_element(c.measured.begin(),c.measured.begin()+k,c.measured.end());a={c.measured[k][1],c.measured[k][2],c.measured[k][0],c.measured[k][0]<.25};}
        else if(c.count)a={c.x/c.count,c.y/c.count,c.estimated/c.count,false};else continue;
        buckets[key(a.x,a.y,1.)].push_back(a);
    }
    std::set<Key> targets;
    for(const auto& k:roi.objects->excluded){double x0=k.first*roi.objects->cellSize,y0=k.second*roi.objects->cellSize;
        for(long long x=static_cast<long long>(std::floor(x0/.1));(x+.5)*.1<x0+roi.objects->cellSize;++x)
            for(long long y=static_cast<long long>(std::floor(y0/.1));(y+.5)*.1<y0+roi.objects->cellSize;++y){double px=(x+.5)*.1,py=(y+.5)*.1;
                if(px>=x0&&py>=y0&&roi.objects->blocksXY(px,py)&&!occupied.count({x,y}))targets.insert({x,y});}
    }
    // 每個物件格獨立求一次局部平面；新增格不參與鄰格擬合。 / Fit each object cell independently; additions never support other fits.
    struct Plane {Eigen::Vector3d coefficients=Eigen::Vector3d::Zero();double x=0,y=0,error=0;bool valid=false,ground=false;};
    std::map<Key,Plane> planes;
    for(const auto& target:targets){double x=(target.first+.5)*.1,y=(target.second+.5)*.1;
        if(roi.excludesNeighbor(x,y)){++result.objectOcclusionRejected;continue;}
        auto slot=key(x,y,roi.objects->cellSize);auto inserted=planes.emplace(slot,Plane{});auto& plane=inserted.first->second;
        if(inserted.second){plane.x=(slot.first+.5)*roi.objects->cellSize;plane.y=(slot.second+.5)*roi.objects->cellSize;
            auto bucket=key(plane.x,plane.y,1.);
            for(double radius:{3.,4.}){std::vector<Anchor> support;
                for(long long dx=-4;dx<=4;++dx)for(long long dy=-4;dy<=4;++dy){auto it=buckets.find({bucket.first+dx,bucket.second+dy});if(it==buckets.end())continue;
                    for(const auto& a:it->second){double ux=a.x-plane.x,uy=a.y-plane.y;if(ux*ux+uy*uy>radius*radius)continue;
                        support.push_back(a);}}
                if(support.size()<12)continue;
                if(support.size()>256){std::vector<Anchor> sampled;for(size_t i=0;i<256;++i)sampled.push_back(support[i*support.size()/256]);support.swap(sampled);}
                Eigen::Vector3d fit=Eigen::Vector3d::Zero();bool clearSupport=false;
                // 依背景高度核對傾斜牆位置；未掃到的牆腳仍作屏障，不能假定可穿越。
                // Evaluate tilted walls at background height; unobserved wall bases remain barriers, never presumed underpasses.
                for(int pass=0;pass<3;++pass){if(support.size()<12)break;
                    std::vector<double> heights;for(const auto& a:support)heights.push_back(a.z);
                    std::nth_element(heights.begin(),heights.begin()+heights.size()/2,heights.end());fit={0,0,heights[heights.size()/2]};
                    for(int iteration=0;iteration<8;++iteration){Eigen::Matrix3d m=Eigen::Matrix3d::Zero();Eigen::Vector3d rhs=Eigen::Vector3d::Zero();
                        for(const auto& a:support){Eigen::Vector3d row(a.x-plane.x,a.y-plane.y,1);double weight=.15/std::max(.15,std::abs(row.dot(fit)-a.z));m+=weight*row*row.transpose();rhs+=weight*row*a.z;}
                        fit=m.ldlt().solve(rhs);if(!fit.allFinite())break;}
                    if(!fit.allFinite())break;
                    if(!walls){clearSupport=true;break;}
                    Point probe{float(plane.x),float(plane.y),float(std::max(0.,fit.z()))};std::vector<Anchor> clear;
                    for(const auto& a:support)if(!walls->blocksSurface(a.x,a.y,probe))clear.push_back(a);
                    if(clear.size()==support.size()){clearSupport=true;break;}support.swap(clear);
                }
                if(!clearSupport||!fit.allFinite()||fit.head<2>().norm()>1.5||fit.z()<-.5)continue;
                Eigen::Matrix3d spread=Eigen::Matrix3d::Zero();double squared=0;size_t inliers=0,ground=0;bool sectors[8]{};
                for(const auto& a:support){double ux=a.x-plane.x,uy=a.y-plane.y;Eigen::Vector3d row(ux,uy,1);double error=row.dot(fit)-a.z;
                    if(std::abs(error)>.35)continue;
                    ++inliers;ground+=a.ground;squared+=error*error;spread+=row*row.transpose();
                    int sector=std::clamp(int((std::atan2(uy,ux)+3.141592653589793)*8/(2*3.141592653589793)),0,7);sectors[sector]=true;}
                if(inliers<12||inliers<.7*support.size()||std::sqrt(squared/inliers)>.2)continue;
                Eigen::Matrix2d xy=(spread.topLeftCorner<2,2>()-spread.topRightCorner<2,1>()*spread.bottomLeftCorner<1,2>()/double(inliers))/double(inliers);
                Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> eig(xy);if(eig.info()!=Eigen::Success||eig.eigenvalues()[0]<.02)continue;
                int covered=0,gap=0,maxGap=0;for(bool b:sectors)covered+=b;for(int i=0;i<16;++i){gap=sectors[i%8]?0:gap+1;maxGap=std::max(maxGap,gap);}
                if(covered<4||maxGap>=4)continue;
                plane.coefficients=fit;plane.error=std::sqrt(squared/inliers);plane.valid=true;
                plane.ground=ground>=.75*inliers&&std::abs(fit.z())<=.35&&fit.head<2>().norm()<=.25;break;
            }
        }
        if(!plane.valid){++result.objectOcclusionRejected;continue;}
        double z=std::max(0.,plane.coefficients.dot(Eigen::Vector3d(x-plane.x,y-plane.y,1)));
        if(knownGround.count(target)){if(z>.6){++result.objectOcclusionRejected;continue;}z=0;}
        if(plane.ground)z=0;
        if((result.flatTopHeight>0&&z>result.flatTopHeight)||z>result.peakHigh+std::max(.5,3*result.fitMedianError)){++result.objectOcclusionRejected;continue;}
        Point p{float(x),float(y),float(z)};
        if(walls&&(walls->isWallPoint(p,walls->tolerance+.071)||walls->blocksSurface(roi.supportX,roi.supportY,p,walls->tolerance+.071))){++result.objectOcclusionRejected;continue;}
        result.model.push_back(p);double delta=std::max(.15,2*plane.error);result.modelHeightRange.push_back({float(std::max(0.,z-delta)),float(z+delta)});
        ++result.objectOcclusionPoints;result.objectGroundPoints+=z==0;
        result.low={std::min(result.low.x,p.x),std::min(result.low.y,p.y),std::min(result.low.z,p.z)};
        result.high={std::max(result.high.x,p.x),std::max(result.high.y,p.y),std::max(result.high.z,p.z)};
    }
}
