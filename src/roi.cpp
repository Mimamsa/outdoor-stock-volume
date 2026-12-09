/**
 * @file roi.cpp
 * @brief 單料堆 ROI 與有實測支撐的小料堆邊界恢復。 / Single-pile ROI and supported small-pile margin recovery.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#include "roi.h"
#include "walls.h"
#include "objects.h"
#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <stdexcept>
#include <queue>
#include <tuple>

namespace {
using Mask=std::vector<unsigned char>;
// 方形形態學核，r 為半徑格數；邊界以 0 處理，完整 padding 避免截斷。
// Square morphology, radius in cells; zero exterior with sufficient padding.
/**
 * @brief 以可分離滑動窗計算方形核膨脹或侵蝕，域外視為 0。 / Apply square dilation or erosion using separable sliding windows and zero exterior.
 * @param[in] input 列優先二值遮罩，大小 w×h。 / Row-major binary mask of size w by h.
 * @param[in] w 欄數。 / Column count.
 * @param[in] h 列數。 / Row count.
 * @param[in] r 方形核半徑（格數）；0 回傳原遮罩。 / Square-kernel radius in cells; zero returns input.
 * @param[in] dilate true 為膨脹，false 為侵蝕。 / True for dilation, false for erosion.
 * @return 與輸入同尺寸的形態學遮罩。 / Morphological mask with the same dimensions.
 */
Mask morph(const Mask& input,size_t w,size_t h,int r,bool dilate) {
    if(!r)return input;
    Mask horizontal(input.size()),out(input.size());
    // 滑動窗以 O(格數) 完成，不讓參數增大時成本變成平方。
    // Sliding windows keep morphology linear in grid size.
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 以滑動窗處理一列或一欄的形態學操作。 / Apply sliding-window morphology along a row or column.
     * @param[in] source 輸入二值遮罩。 / Input binary mask.
     * @param[in,out] dest 輸出的形態學遮罩。 / Output morphology mask.
     * @param[in] start 起始陣列索引或箭頭起點（依型別）。 / Starting array index or arrow start, depending on type.
     * @param[in] stride 相鄰元素的索引間隔。 / Index stride between elements.
     * @param[in] n 處理元素個數。 / Number of elements to process.
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @par 輸出與副作用 / Output and effects
     * 無回傳值；依上述功能更新捕獲的容器、狀態或繪圖輸出。 / No return value; updates captured containers, state or rendering as described above.
     * @endcond
     */
    auto line=[&](const Mask& source,Mask& dest,size_t start,size_t stride,size_t n) {
        int sum=0;
        for(int k=0;k<=r&&size_t(k)<n;++k)sum+=source[start+size_t(k)*stride]!=0;
        for(size_t i=0;i<n;++i) {
            dest[start+i*stride]=dilate?sum>0:sum==2*r+1;
            if(i>=size_t(r))sum-=source[start+(i-size_t(r))*stride]!=0;
            if(i+size_t(r)+1<n)sum+=source[start+(i+size_t(r)+1)*stride]!=0;
        }
    };
    for(size_t y=0;y<h;++y)line(input,horizontal,y*w,1,w);
    for(size_t x=0;x<w;++x)line(horizontal,out,x,w,h);
    return out;
}
/** @brief 查詢實測是否落在局部斜面高度帶。 / Test an observation against a local measured-surface band.
 * @param[in] band 中心 XY/Z 與兩軸斜率。 / Center XY/Z and XY slopes.
 * @param[in] point 實測點（m）。 / Measured point (m).
 * @return 距斜面垂直高度不超過 0.25 m 時為 true。 / True within 0.25 m vertical residual.
 */
bool inSurfaceBand(const std::array<double,5>& band,const Point& point) {
    return std::abs(point.z-band[2]-band[3]*(point.x-band[0])-band[4]*(point.y-band[1]))<=.25;
}
/** @brief 以較高核心競爭及實測低谷排除相鄰料堆，不改動量測。 / Exclude adjacent piles using elevated-core competition and observed valleys.
 * @param[in] points 地面歸零的完整量測（m）。 / Complete ground-normalized observations (m).
 * @param[in] o ROI 設定，距離單位公尺。 / ROI settings, distances in meters.
 * @param[in,out] result ROI 幾何與排除統計。 / ROI geometry and exclusion statistics.
 * @param[in] supported 閉運算支撐域。 / Closed support domain.
 * @param[in] blocked 牆面硬屏障。 / Hard wall barriers.
 * @param[in] measured 每格來源點數。 / Source counts per cell.
 * @param[in] top 每格最高離地量測；無離地點為負無限。 / Highest elevated measurement per cell, negative infinity if absent.
 * @param[in,out] selected 最終候選 ROI，移除有低谷證據的鄰堆流域。 / Candidate ROI; remove neighboring basins supported by valleys.
 * @par 輸出 / Output
 * 無回傳值；新增排除遮罩供後續補償共用，所有來源點保持不變。 / No return; adds a shared completion exclusion mask and leaves observations unchanged.
 */
void excludeNeighbors(const std::vector<Point>& points,const RoiOptions& o,RoiResult& result,
    const Mask& supported,const Mask& blocked,const std::vector<uint32_t>& measured,
    const std::vector<float>& top,Mask& selected) {
    if(!o.separateNeighbors||result.coreAdapted||result.usedCoreRadius<1.)return;
    const size_t w=result.width,h=result.height,n=w*h;
    std::vector<float> heights;
    for(size_t i=0;i<n;++i)if(selected[i]&&std::isfinite(top[i]))heights.push_back(top[i]);
    if(heights.empty())return;
    size_t q=(heights.size()-1)*9/10;std::nth_element(heights.begin(),heights.begin()+q,heights.end());
    if(heights[q]<std::max(3.,4*o.minHeight))return;
    const double threshold=std::max(2*o.minHeight,.15*heights[q]);
    std::vector<uint32_t> highCount(n);
    for(const auto& p:points)if(std::isfinite(p.x)&&std::isfinite(p.y)&&std::isfinite(p.z)&&p.z>=threshold) {
        size_t i=size_t(std::floor((p.y-result.y0)/o.cellSize))*w+size_t(std::floor((p.x-result.x0)/o.cellSize));++highCount[i];
    }
    Mask high(n);for(size_t i=0;i<n;++i)high[i]=!blocked[i]&&highCount[i]>=o.minPointsPerCell;
    int bridge=int(std::ceil(o.bridgeDistance/o.cellSize));
    int radius=int(std::ceil(std::max(1.,result.usedCoreRadius*.5)/o.cellSize));
    auto cores=morph(morph(high,w,h,bridge,true),w,h,bridge,false);
    cores=morph(morph(cores,w,h,radius,false),w,h,radius,true);
    for(size_t i=0;i<n;++i)cores[i]=cores[i]&&supported[i]&&!blocked[i];
    std::vector<int> coreLabel(n);std::vector<size_t> queue;
    /** @brief 較高核心的實測支撐、主 ROI 重疊與形狀檢查。 / Elevated-core measured support, ROI overlap and shape validation. */
    struct Core {size_t support=0,overlap=0;bool compact=false;};
    std::vector<Core> groups(1);
    for(size_t start=0;start<n;++start)if(cores[start]&&!coreLabel[start]) {
        int id=int(groups.size());queue={start};coreLabel[start]=id;Core group;
        double sx=0,sy=0,sxx=0,sxy=0,syy=0,ox=double(start%w),oy=double(start/w);
        for(size_t k=0;k<queue.size();++k){size_t i=queue[k];
            if(high[i]){++group.support;group.overlap+=selected[i]!=0;double x=double(i%w)-ox,y=double(i/w)-oy;sx+=x;sy+=y;sxx+=x*x;sxy+=x*y;syy+=y*y;}
            for(int dy=-1;dy<=1;++dy)for(int dx=-1;dx<=1;++dx){long long x=static_cast<long long>(i%w)+dx,y=static_cast<long long>(i/w)+dy;
                if(x<0||y<0||x>=static_cast<long long>(w)||y>=static_cast<long long>(h))continue;
                size_t j=size_t(y)*w+size_t(x);if(cores[j]&&!coreLabel[j]){coreLabel[j]=id;queue.push_back(j);}
            }
        }
        if(group.support>=3){double count=double(group.support),xx=sxx/count-sx*sx/(count*count),yy=syy/count-sy*sy/(count*count),xy=sxy/count-sx*sy/(count*count);
            double delta=std::hypot(xx-yy,2*xy),small=(xx+yy-delta)/2,large=(xx+yy+delta)/2;group.compact=small>1e-9&&large<=16*small;
        }
        groups.push_back(group);
    }
    // 至少兩個實際開運算核面積的量測支撐，不以填補出的面積湊門檻。
    // Require measured support covering at least two actual opening-kernel areas, never inferred area.
    const double kernelSide=(2*radius+1)*o.cellSize;
    const double minArea=std::max(o.minArea,2*kernelSide*kernelSide);
    int primary=0;size_t overlap=0;
    for(size_t id=1;id<groups.size();++id)if(groups[id].compact&&groups[id].support*o.cellSize*o.cellSize>=minArea&&groups[id].overlap>overlap){primary=int(id);overlap=groups[id].overlap;}
    if(!primary)return;
    std::vector<int> owners(groups.size());owners[size_t(primary)]=1;int next=2;
    for(size_t id=1;id<groups.size();++id)if(int(id)!=primary&&groups[id].compact&&groups[id].support*o.cellSize*o.cellSize>=minArea)owners[id]=next++;
    if(next==2)return;
    using Node=std::tuple<double,int,size_t>;
    std::priority_queue<Node,std::vector<Node>,std::greater<Node>> pending;
    std::vector<double> distance(n,std::numeric_limits<double>::infinity());std::vector<int> owner(n);
    for(size_t i=0;i<n;++i)if(coreLabel[i]&&owners[size_t(coreLabel[i])]){owner[i]=owners[size_t(coreLabel[i])];distance[i]=0;pending.emplace(0,owner[i],i);}
    while(!pending.empty()) {
        auto [d,id,i]=pending.top();pending.pop();if(d!=distance[i]||id!=owner[i])continue;
        for(int dy=-1;dy<=1;++dy)for(int dx=-1;dx<=1;++dx){if(!dx&&!dy)continue;
            long long x=static_cast<long long>(i%w)+dx,y=static_cast<long long>(i/w)+dy;
            if(x<0||y<0||x>=static_cast<long long>(w)||y>=static_cast<long long>(h))continue;
            size_t j=size_t(y)*w+size_t(x);if(blocked[j]||(!supported[j]&&!selected[j]))continue;
            if(dx&&dy&&(blocked[size_t(i/w)*w+size_t(x)]||blocked[size_t(y)*w+i%w]))continue;
            double nd=d+(dx&&dy?std::sqrt(2.):1.);
            if(nd<distance[j]-1e-9){distance[j]=nd;owner[j]=id;pending.emplace(nd,id,j);}
        }
    }
    Mask low(n);for(size_t i=0;i<n;++i)low[i]=measured[i]>=o.minPointsPerCell&&top[i]<threshold*.6;
    auto nearLow=morph(low,w,h,int(std::ceil(1./o.cellSize)),true);
    std::vector<size_t> boundary(size_t(next),0),valley(size_t(next),0);
    for(size_t i=0;i<n;++i)if(selected[i]&&owner[i]==1){int adjacent[8]{},count=0;
        for(int dy=-1;dy<=1;++dy)for(int dx=-1;dx<=1;++dx){if(!dx&&!dy)continue;long long x=static_cast<long long>(i%w)+dx,y=static_cast<long long>(i/w)+dy;
            if(x<0||y<0||x>=static_cast<long long>(w)||y>=static_cast<long long>(h))continue;
            int id=owner[size_t(y)*w+size_t(x)];if(id>1&&std::find(adjacent,adjacent+count,id)==adjacent+count)adjacent[count++]=id;
        }
        for(int k=0;k<count;++k){++boundary[size_t(adjacent[k])];valley[size_t(adjacent[k])]+=nearLow[i]!=0;}
    }
    std::vector<bool> reject(size_t(next),false);bool split=false;
    for(int id=2;id<next;++id)if(boundary[size_t(id)]>=std::max<size_t>(6,size_t(std::ceil(2./o.cellSize)))&&double(valley[size_t(id)])>=.6*boundary[size_t(id)]){reject[size_t(id)]=true;split=true;}
    if(!split)return;
    result.neighborExclusion.assign(n,0);result.neighborHeightThreshold=threshold;
    for(size_t i=0;i<n;++i)if(owner[i]>1&&reject[size_t(owner[i])]){result.neighborExclusion[i]=1;++result.neighborExcludedCells;if(selected[i]){selected[i]=0;++result.neighborRemovedCells;}}
    result.contactCells=std::count(selected.begin(),selected.end(),3);
}

}
bool RoiResult::excludesNeighbor(double x,double y) const {
    if(neighborExclusion.empty()||!std::isfinite(x)||!std::isfinite(y))return false;
    double ix=std::floor((x-x0)/cellSize),iy=std::floor((y-y0)/cellSize);
    return ix>=0&&iy>=0&&ix<double(width)&&iy<double(height)&&neighborExclusion[size_t(iy)*width+size_t(ix)];
}
bool RoiResult::contains(double x,double y) const {
    if(!valid||!std::isfinite(x)||!std::isfinite(y))return false;
    if(excludesNeighbor(x,y)||(objects&&objects->blocksXY(x,y)))return false;
    const double ix=std::floor((x-x0)/cellSize),iy=std::floor((y-y0)/cellSize);
    if(ix<0||iy<0||ix>=double(width)||iy>=double(height))return false;
    if(islandFootprint.count({int64_t(std::floor(x/fringeSpacing)),int64_t(std::floor(y/fringeSpacing))}))return true;
    auto value=mask[size_t(iy)*width+size_t(ix)];
    if(value==4)return fringeFootprint.count({int64_t(std::floor(x/fringeSpacing)),int64_t(std::floor(y/fringeSpacing))})!=0;
    if(value==3&&contactWalls)return !contactWalls->blocksXY(x,y,0)&&!contactWalls->crossesXY(supportX,supportY,x,y);
    return value!=0;
}
bool RoiResult::contains(const Point& point) const {
    if(!valid||!std::isfinite(point.x)||!std::isfinite(point.y)||!std::isfinite(point.z))return false;
    if(excludesNeighbor(point.x,point.y)||(objects&&objects->blocksXY(point.x,point.y)))return false;
    if(islandPoints.count({point.x,point.y,point.z}))return true;
    double x=std::floor((point.x-x0)/cellSize),y=std::floor((point.y-y0)/cellSize);
    if(x<0||y<0||x>=double(width)||y>=double(height))return false;
    size_t slot=size_t(y)*width+size_t(x);auto value=mask[slot];
    if(value==5){auto it=surfaceBands.find(slot);return it!=surfaceBands.end()&&inSurfaceBand(it->second,point);}
    if(value==4)return fringePoints.count({point.x,point.y,point.z})!=0;
    if(value==3&&contactWalls)return !contactWalls->isWallPoint(point)&&!contactWalls->blocksSurface(supportX,supportY,point);
    return value!=0;
}
/**
 * @cond IMPLEMENTATION_NOTES
 * @brief 由離地支撐與形態學建立 ROI，恢復有實測支撐的小料堆邊界。 / Build ROI from elevated support and morphology, recovering supported small-pile margins.
 * @param[in] points 完整來源點雲（m），保留供幾何限制，不受預覽抽樣影響。 / Full source cloud (m), retained for geometric constraints and independent of preview sampling.
 * @param[in] o 此階段設定；長度為公尺，角度另註。 / Stage options; lengths in meters unless otherwise specified.
 * @param[in] walls 有限牆面報告；指標為 nullptr 時不使用牆限制。 / Finite-wall report; a null pointer disables wall constraints.
 * @return ROI 遮罩、邊界與統計；不適用時 valid=false 並附 error。 / ROI mask, boundary and statistics; invalid with error when unsupported.
 * @endcond
 */
RoiResult extractPileRoi(const std::vector<Point>& points,const RoiOptions& o,const WallReport* walls) {
    RoiResult result;result.cellSize=o.cellSize;
    if(!std::isfinite(o.cellSize)||o.cellSize<.1||o.cellSize>5||
       !std::isfinite(o.minHeight)||o.minHeight<=0||!std::isfinite(o.keepHeight)||o.keepHeight<0||o.keepHeight>o.minHeight||
       !std::isfinite(o.bridgeDistance)||o.bridgeDistance<0||o.bridgeDistance>5||
       !std::isfinite(o.coreRadius)||o.coreRadius<0||o.coreRadius>5||
       !std::isfinite(o.margin)||o.margin<0||o.margin>5||!o.minPointsPerCell||!std::isfinite(o.minArea)||o.minArea<=0||!std::isfinite(o.minRecoveryArea)||o.minRecoveryArea<=0) {
        result.error="無效 ROI 參數";return result;
    }
    double xmin=1e300,ymin=1e300,xmax=-1e300,ymax=-1e300;
    for(const auto& p:points)if(std::isfinite(p.x)&&std::isfinite(p.y)&&std::isfinite(p.z)) {
        xmin=std::min(xmin,double(p.x));xmax=std::max(xmax,double(p.x));ymin=std::min(ymin,double(p.y));ymax=std::max(ymax,double(p.y));
    }
    if(xmin>xmax){result.error="ROI 無有效點";return result;}
    if(std::max({std::abs(xmin),std::abs(xmax),std::abs(ymin),std::abs(ymax)})>1e12){result.error="ROI 座標過大，需先轉為局部座標";return result;}
    int bridge=int(std::ceil(o.bridgeDistance/o.cellSize)),margin=int(std::ceil(o.margin/o.cellSize));
    const int core=int(std::ceil(o.coreRadius/o.cellSize));
    const int padding=bridge*2+core*2+margin+2;
    result.x0=std::floor(xmin/o.cellSize)*o.cellSize-padding*o.cellSize;
    result.y0=std::floor(ymin/o.cellSize)*o.cellSize-padding*o.cellSize;
    double wf=std::floor((xmax-result.x0)/o.cellSize)+padding+1,hf=std::floor((ymax-result.y0)/o.cellSize)+padding+1;
    if(!std::isfinite(wf)||!std::isfinite(hf)||wf>4000000||hf>4000000||wf*hf>4000000) {
        result.error="ROI 格網超過 400 萬格，保留完整結果";return result;
    }
    size_t w=result.width=size_t(wf),h=result.height=size_t(hf),n=w*h;
    std::vector<uint32_t> above(n),measured(n),lowSupport(n);
    std::vector<float> top(n,-std::numeric_limits<float>::infinity());
    std::vector<float> bottom(n,std::numeric_limits<float>::infinity());
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 將 XY 轉為列優先格網索引。 / Map XY to a row-major grid index.
     * @param[in] p 輸入點或點雲（m）。 / Input point or point cloud (m).
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 格網索引；有邊界檢查的版本在域外回傳 -1。 / Grid index; checked variants return -1 outside the grid.
     * @endcond
     */
    auto index=[&](const Point& p){return size_t(std::floor((double(p.y)-result.y0)/o.cellSize))*w+size_t(std::floor((double(p.x)-result.x0)/o.cellSize));};
    for(const auto& p:points)if(std::isfinite(p.x)&&std::isfinite(p.y)&&std::isfinite(p.z)) {
        size_t i=index(p);++measured[i];if(p.z>=o.minHeight)++above[i];
        if(p.z>=o.keepHeight){++lowSupport[i];top[i]=std::max(top[i],p.z);bottom[i]=std::min(bottom[i],p.z);}
    }
    Mask blocked(n);
    if(walls&&!walls->strips.empty())for(size_t y=0;y<h;++y)for(size_t x=0;x<w;++x)
        blocked[y*w+x]=walls->blocksXY(result.x0+(x+.5)*o.cellSize,result.y0+(y+.5)*o.cellSize,o.cellSize);
    Mask seed(n);
    for(size_t i=0;i<n;++i)seed[i]=!blocked[i]&&above[i]>=o.minPointsPerCell;
    // 先閉運算連接小缺口；以有量測支撐的格數選主體，不以填補面積投票。
    // Close small gaps, then rank components by observed seed area rather than inferred area.
    Mask closed=morph(morph(seed,w,h,bridge,true),w,h,bridge,false),seen(n),selected(n);
    // 開運算斷開細長牆面與連接，優先找寬廣料堆核心，再恢復同核尺寸。
    // Opening disconnects thin walls/bridges before selecting a broad pile core.
    const Mask supported=closed;
    result.eligibleSeedCells=std::count(seed.begin(),seed.end(),1);
    result.requestedCoreRadius=o.coreRadius;
    size_t bestSupport=0;std::vector<size_t> queue,best;
    // Prefer the requested width. Only retry if it yields insufficient observed
    // support; never remove opening entirely to force a small scene to succeed.
    const int minimumCore=o.adaptiveCore?std::min(core,int(std::ceil(1./o.cellSize))):core;
    for(int radius=core;radius>=minimumCore;--radius) {
        closed=morph(morph(supported,w,h,radius,false),w,h,radius,true);
        for(size_t i=0;i<n;++i)if(blocked[i])closed[i]=0;
        seen.assign(n,0);bestSupport=0;best.clear();
        for(size_t start=0;start<n;++start)if(closed[start]&&!seen[start]) {
            queue.clear();queue.push_back(start);seen[start]=1;size_t support=0;
            double sx=0,sy=0,sxx=0,sxy=0,syy=0;
            // Center moments on a local grid reference to avoid cancellation.
            const double originX=double(start%w),originY=double(start/w);
            for(size_t k=0;k<queue.size();++k) {
                size_t i=queue[k],x=i%w,y=i/w;
                if(seed[i]){++support;double px=double(x)-originX,py=double(y)-originY;sx+=px;sy+=py;sxx+=px*px;sxy+=px*py;syy+=py*py;}
                for(int dy=-1;dy<=1;++dy)for(int dx=-1;dx<=1;++dx) {
                    auto xx=static_cast<long long>(x)+dx,yy=static_cast<long long>(y)+dy;
                    if(xx<0||yy<0||xx>=static_cast<long long>(w)||yy>=static_cast<long long>(h))continue;
                    size_t j=size_t(yy)*w+size_t(xx);if(closed[j]&&!seen[j]){seen[j]=1;queue.push_back(j);}
                }
            }
            if(radius<core) {
                if(support<3)continue;
                double count=double(support),xx=sxx/count-sx*sx/(count*count),yy=syy/count-sy*sy/(count*count),xy=sxy/count-sx*sy/(count*count);
                double delta=std::hypot(xx-yy,2*xy),small=(xx+yy-delta)/2,large=(xx+yy+delta)/2;
                if(small<=1e-9||large>16*small)continue; // PCA length/width <= 4.
            }
            if(support>bestSupport){bestSupport=support;best=queue;}
        }
        result.usedCoreRadius=radius*o.cellSize;result.coreAdapted=radius<core;
        if(bestSupport*o.cellSize*o.cellSize>=o.minArea)break;
    }
    result.seedCells=bestSupport;
    if(bestSupport*o.cellSize*o.cellSize<o.minArea){result.error=QString("找不到足夠料堆核心：離地種子 %1 格，開運算半徑 %2 m，主體支撐 %3 m²（至少 %4 m²）").arg(qulonglong(result.eligibleSeedCells)).arg(result.usedCoreRadius,0,'f',2).arg(bestSupport*o.cellSize*o.cellSize,0,'f',2).arg(o.minArea,0,'f',2);return result;}
    for(auto i:best)selected[i]=1;
    // A fallback core proves that the requested opening is too large for this
    // scene. Reconstruct its measured shoulders before applying the toe margin.
    // Growth is limited by the accepted radius and the original closed support:
    // it cannot flood an entire thin attachment, cross walls or join a detached
    // component. A successful original-scale core keeps its existing behavior.
    if(result.coreAdapted) {
        std::vector<int> depth(n,-1);queue.clear();
        for(size_t i=0;i<n;++i)if(selected[i]){depth[i]=0;queue.push_back(i);}
        const int maxSteps=int(std::lround(result.usedCoreRadius/o.cellSize));
        for(size_t k=0;k<queue.size();++k) {
            size_t i=queue[k];if(depth[i]>=maxSteps)continue;
            const long long adjacent[]{i%w?static_cast<long long>(i)-1:-1,i%w+1<w?static_cast<long long>(i)+1:-1,i>=w?static_cast<long long>(i-w):-1,i+w<n?static_cast<long long>(i+w):-1};
            for(auto j:adjacent)if(j>=0&&depth[size_t(j)]<0&&supported[size_t(j)]&&!blocked[size_t(j)]) {
                depth[size_t(j)]=depth[i]+1;selected[size_t(j)]=1;queue.push_back(size_t(j));
            }
        }
    }
    // 補入被主體包圍的孔洞；與外界連通的大缺口保持未知，不用凸包跨接。
    // Include enclosed holes only; large gaps open to the exterior remain outside, without a convex hull.
    seen.assign(n,0);queue.clear();queue.push_back(0);seen[0]=1;
    // 牆格視為外部邊界，禁止封洞或外擴把牆面重新納入。
    // Wall cells seed the exterior flood so hole inclusion cannot resurrect them.
    for(size_t i=0;i<n;++i)if(blocked[i]&&!seen[i]){seen[i]=1;queue.push_back(i);}
    for(size_t k=0;k<queue.size();++k) {
        size_t i=queue[k],x=i%w,y=i/w;
        const long long neighbors[]{x?static_cast<long long>(i)-1:-1,x+1<w?static_cast<long long>(i)+1:-1,y?static_cast<long long>(i)-static_cast<long long>(w):-1,y+1<h?static_cast<long long>(i)+static_cast<long long>(w):-1};
        for(auto j:neighbors)if(j>=0&&!selected[size_t(j)]&&!seen[size_t(j)]){seen[size_t(j)]=1;queue.push_back(size_t(j));}
    }
    for(size_t i=0;i<n;++i)if(!seen[i])selected[i]=1;
    selected=morph(selected,w,h,margin,true);
    for(size_t i=0;i<n;++i)if(blocked[i])selected[i]=0;
    // Opening identifies a broad core, not the final measured boundary. Recover
    // supported wall-side shoulders removed by opening, using bounded geodesic
    // growth rather than a one-cell dilation of only wall-intersecting cells.
    if(walls&&!walls->strips.empty()) {
        double weight=0;
        for(size_t i=0;i<n;++i)if(selected[i]&&above[i]) {
            double count=above[i];weight+=count;
            result.supportX+=count*(result.x0+(i%w+.5)*o.cellSize);
            result.supportY+=count*(result.y0+(i/w+.5)*o.cellSize);
        }
        if(weight>0) {
            result.supportX/=weight;result.supportY/=weight;
            const double reach=std::max(o.cellSize,o.coreRadius+o.bridgeDistance);
            auto nearby=morph(selected,w,h,int(std::ceil(reach/o.cellSize)),true);
            std::vector<uint32_t> contact(n);
            for(const auto& p:points)if(std::isfinite(p.x)&&std::isfinite(p.y)&&std::isfinite(p.z)&&p.z>=o.minHeight) {
                size_t i=index(p);
                if(!selected[i]&&nearby[i]&&(supported[i]||above[i]>=o.minPointsPerCell)&&
                   walls->blocksXY(p.x,p.y,reach*2)&&!walls->isWallPoint(p)&&
                   !walls->blocksSurface(result.supportX,result.supportY,p))++contact[i];
            }
            // Four-neighbor growth cannot jump a band of empty ground or a wall.
            std::vector<int> depth(n,-1);queue.clear();
            for(size_t i=0;i<n;++i)if(selected[i]){depth[i]=0;queue.push_back(i);}
            const int maxSteps=int(std::ceil(reach/o.cellSize));
            for(size_t k=0;k<queue.size();++k) {
                size_t i=queue[k];if(depth[i]>=maxSteps)continue;
                const long long adjacent[]{i%w?static_cast<long long>(i)-1:-1,i%w+1<w?static_cast<long long>(i)+1:-1,i>=w?static_cast<long long>(i-w):-1,i+w<n?static_cast<long long>(i+w):-1};
                for(auto j:adjacent)if(j>=0&&depth[size_t(j)]<0&&contact[size_t(j)]>=o.minPointsPerCell) {
                    depth[size_t(j)]=depth[i]+1;selected[size_t(j)]=3;++result.contactCells;queue.push_back(size_t(j));
                }
            }
            if(result.contactCells)result.contactWalls=std::make_shared<WallReport>(*walls);
        }
    }
    // 開運算只用於辨識主核心；一般料堆的窄側坡也可能被侵蝕，不能僅對小料堆恢復。
    // Opening identifies the core, but also erodes narrow flanks of full-size piles.
    // Recover coherent measured flanks, followed by bounded toe growth;
    // retain core support, wall barriers and subsequent neighbor competition.
    if((result.coreAdapted||o.recoverMeasuredBoundary)&&o.keepHeight>0) {
        Mask continuous(n);
        std::map<size_t,std::vector<const Point*>> sloping;
        for(size_t i=0;i<n;++i)continuous[i]=top[i]-bottom[i]<=o.minHeight;
        for(const auto& p:points)if(std::isfinite(p.x)&&std::isfinite(p.y)&&std::isfinite(p.z)&&p.z>=o.keepHeight) {
            size_t i=index(p);
            if(!selected[i]&&!blocked[i]&&!continuous[i]&&lowSupport[i]>=12)sloping[i].push_back(&p);
        }
        // Height range alone confuses a genuine slope with a vertical/mixed
        // surface. Larger ranges need broad XY support and a coherent plane.
        for(const auto& entry:sloping) {
            Eigen::Vector3d mean=Eigen::Vector3d::Zero();
            for(const auto* p:entry.second)mean+=Eigen::Vector3d(p->x,p->y,p->z);
            mean/=double(entry.second.size());
            Eigen::Matrix2d cov=Eigen::Matrix2d::Zero();Eigen::Vector2d rhs=Eigen::Vector2d::Zero();
            for(const auto* p:entry.second){Eigen::Vector3d d=Eigen::Vector3d(p->x,p->y,p->z)-mean;cov+=d.head<2>()*d.head<2>().transpose();rhs+=d.head<2>()*d.z();}
            Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> eig(cov/double(entry.second.size()));
            if(eig.eigenvalues().minCoeff()<.0025)continue;
            Eigen::Vector2d slope=cov.ldlt().solve(rhs);
            if(!slope.allFinite())continue;
            double squared=0,maximum=0;
            for(const auto* p:entry.second){Eigen::Vector3d d=Eigen::Vector3d(p->x,p->y,p->z)-mean;double residual=d.z()-slope.dot(d.head<2>());squared+=residual*residual;maximum=std::max(maximum,std::abs(residual));}
            if(slope.norm()<=2.&&std::sqrt(squared/entry.second.size())<=(result.coreAdapted?.06:.1)&&maximum<=(result.coreAdapted?.12:.25)){continuous[entry.first]=1;continue;}
            if(result.coreAdapted)continue;
            // 少數高處雜點不應刪掉整格料面；穩健擬合後逐點限制高度，避免把雜點收回。
            // Fit through minority contamination, then retain only observations close to the supported surface.
            std::vector<double> heights;for(const auto* p:entry.second)heights.push_back(p->z);
            size_t median=(heights.size()-1)/2;std::nth_element(heights.begin(),heights.begin()+median,heights.end());
            Eigen::Vector3d plane(0,0,heights[median]);bool valid=true;
            for(int iteration=0;iteration<8;++iteration){Eigen::Matrix3d matrix=Eigen::Matrix3d::Zero();Eigen::Vector3d rhs=Eigen::Vector3d::Zero();
                for(const auto* p:entry.second){Eigen::Vector3d row(p->x-mean.x(),p->y-mean.y(),1);double residual=row.dot(plane)-p->z;
                    double weight=std::min(1.,.08/std::max(1e-9,std::abs(residual)));matrix+=weight*row*row.transpose();rhs+=weight*row*p->z;}
                Eigen::LDLT<Eigen::Matrix3d> solver(matrix);if(solver.info()!=Eigen::Success||solver.vectorD().minCoeff()<1e-6){valid=false;break;}
                plane=solver.solve(rhs);if(!plane.allFinite()){valid=false;break;}
            }
            if(!valid||plane.head<2>().norm()>2.)continue;
            size_t inliers=0;double residualSquared=0;Eigen::Vector2d center=Eigen::Vector2d::Zero();
            for(const auto* p:entry.second){double residual=p->z-plane.z()-plane.x()*(p->x-mean.x())-plane.y()*(p->y-mean.y());
                if(std::abs(residual)<=.2){++inliers;residualSquared+=residual*residual;center+=Eigen::Vector2d(p->x-mean.x(),p->y-mean.y());}}
            if(inliers<12||inliers<.65*entry.second.size()||std::sqrt(residualSquared/inliers)>.12)continue;
            center/=double(inliers);Eigen::Matrix2d inlierCov=Eigen::Matrix2d::Zero();
            for(const auto* p:entry.second){double residual=p->z-plane.z()-plane.x()*(p->x-mean.x())-plane.y()*(p->y-mean.y());
                if(std::abs(residual)<=.2){Eigen::Vector2d d(p->x-mean.x()-center.x(),p->y-mean.y()-center.y());inlierCov+=d*d.transpose();}}
            Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> inlierEig(inlierCov/double(inliers));
            if(inlierEig.eigenvalues().minCoeff()<.0025)continue;
            continuous[entry.first]=1;
            result.surfaceBands[entry.first]={mean.x(),mean.y(),plane.z(),plane.x(),plane.y()};
        }
        Mask candidate(n);
        for(size_t i=0;i<n;++i)candidate[i]=!selected[i]&&!blocked[i]&&
            lowSupport[i]>=o.minPointsPerCell&&double(lowSupport[i])>=.5*measured[i]&&
            continuous[i];
        // Require a compact measured patch (default 0.75 m², at least three cells). A few isolated
        // high returns above a mostly bare-ground cell cannot authorize growth.
        const Mask frozenSelected=selected;
        seen.assign(n,0);
        const size_t minPatch=std::max<size_t>(3,size_t(std::min(double(n)+1,std::ceil(o.minRecoveryArea/(o.cellSize*o.cellSize)))));
        for(size_t start=0;start<n;++start)if(candidate[start]&&!seen[start]) {
            queue.clear();queue.push_back(start);seen[start]=1;
            for(size_t k=0;k<queue.size();++k) {
                size_t i=queue[k];
                const long long adjacent[]{i%w?static_cast<long long>(i)-1:-1,i%w+1<w?static_cast<long long>(i)+1:-1,i>=w?static_cast<long long>(i-w):-1,i+w<n?static_cast<long long>(i+w):-1};
                for(auto j:adjacent)if(j>=0&&candidate[size_t(j)]&&!seen[size_t(j)]){seen[size_t(j)]=1;queue.push_back(size_t(j));}
            }
            if(queue.size()<minPatch){for(auto i:queue)candidate[i]=0;continue;}
        }
        if(!result.coreAdapted) {
            // 以較小寬度核檢查已量到的側坡，恢復同主核心連通的寬側坡。
            // Reconstruct measured flanks through a smaller width filter; never synthesize missing cells.
            // Ground-dominated cells and incoherent/multilevel patches remain outside this domain.
            Mask broad(n);
            for(size_t i=0;i<n;++i)broad[i]=!blocked[i]&&above[i]>=o.minPointsPerCell&&(frozenSelected[i]||candidate[i]);
            broad=morph(morph(broad,w,h,bridge,true),w,h,bridge,false);
            int flankRadius=int(std::ceil(.5/o.cellSize));
            broad=morph(morph(broad,w,h,flankRadius,false),w,h,flankRadius,true);
            // 少數孤立低點不構成穿過料堆的地面帶；要求鄰域有多數實測空地格。
            // A ground barrier needs spatially coherent observations, not isolated low returns.
            Mask ground(n);
            for(size_t i=0;i<n;++i)ground[i]=measured[i]>=o.minPointsPerCell&&double(lowSupport[i])<.5*measured[i];
            for(size_t i=0;i<n;++i){int support=0;
                for(int dy=-1;dy<=1;++dy)for(int dx=-1;dx<=1;++dx){long long x=static_cast<long long>(i%w)+dx,y=static_cast<long long>(i/w)+dy;
                    if(x>=0&&y>=0&&x<static_cast<long long>(w)&&y<static_cast<long long>(h))support+=ground[size_t(y)*w+size_t(x)];}
                if(blocked[i]||(ground[i]&&support>=5))broad[i]=0;
            }
            seen.assign(n,0);queue.clear();
            for(size_t i=0;i<n;++i)if(broad[i]&&frozenSelected[i]&&above[i]>=o.minPointsPerCell){seen[i]=1;queue.push_back(i);}
            std::vector<size_t> recovered;
            for(size_t k=0;k<queue.size();++k){size_t i=queue[k];
                if(candidate[i]&&above[i]>=o.minPointsPerCell)recovered.push_back(i);
                const long long adjacent[]{i%w?static_cast<long long>(i)-1:-1,i%w+1<w?static_cast<long long>(i)+1:-1,i>=w?static_cast<long long>(i-w):-1,i+w<n?static_cast<long long>(i+w):-1};
                for(auto j:adjacent)if(j>=0&&broad[size_t(j)]&&!seen[size_t(j)]){seen[size_t(j)]=1;queue.push_back(size_t(j));}
            }
            if(recovered.size()*o.cellSize*o.cellSize>=o.minArea)
                for(size_t i:recovered){selected[i]=1;++result.lowCells;}
        }
        std::vector<int> depth(n,-1);queue.clear();
        for(size_t i=0;i<n;++i)if(selected[i]){depth[i]=0;queue.push_back(i);}
        const int maxSteps=int(std::ceil((result.usedCoreRadius+o.bridgeDistance)/o.cellSize));
        for(size_t k=0;k<queue.size();++k) {
            size_t i=queue[k];if(depth[i]>=maxSteps)continue;
            const long long adjacent[]{i%w?static_cast<long long>(i)-1:-1,i%w+1<w?static_cast<long long>(i)+1:-1,i>=w?static_cast<long long>(i-w):-1,i+w<n?static_cast<long long>(i+w):-1};
            for(auto j:adjacent)if(j>=0&&depth[size_t(j)]<0&&candidate[size_t(j)]) {
                depth[size_t(j)]=depth[i]+1;selected[size_t(j)]=1;++result.lowCells;queue.push_back(size_t(j));
            }
        }
        // Boundary cells mix low toes and bare ground. Permit one weaker ring
        // only around newly recovered strong support, never as recursive seeds.
        std::vector<size_t> fringe;
        for(size_t i=0;i<n;++i)if(depth[i]>0&&depth[i]<maxSteps) {
            const long long adjacent[]{i%w?static_cast<long long>(i)-1:-1,i%w+1<w?static_cast<long long>(i)+1:-1,i>=w?static_cast<long long>(i-w):-1,i+w<n?static_cast<long long>(i+w):-1};
            for(auto j:adjacent)if(j>=0&&!selected[size_t(j)]&&!blocked[size_t(j)]&&
                lowSupport[size_t(j)]>=o.minPointsPerCell&&double(lowSupport[size_t(j)])>=.2*measured[size_t(j)]&&
                continuous[size_t(j)])fringe.push_back(size_t(j));
        }
        for(auto i:fringe)if(!selected[i]){selected[i]=1;++result.lowCells;}
        for(const auto& band:result.surfaceBands)if(selected[band.first]==1)selected[band.first]=5;
        // Final boundary refinement works on individual measurements, not the
        // fraction of a coarse cell occupied by material. Freeze all supporters
        // so accepted fringe points never become seeds for outward flooding.
        using Bin=std::array<int64_t,2>;
        std::map<Bin,std::vector<const Point*>> bins;
        constexpr double radius=.4;
        /**
         * @cond LOCAL_CALLBACKS
         * @brief 計算細緻坡腳搜尋的 XY 分桶。 / Compute XY bins for fine-toe support searches.
         * @param[in] p 輸入點或點雲（m）。 / Input point or point cloud (m).
         * @par 輸入與捕獲 / Input and captures
         * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
         * @return 二維整數桶索引。 / Two-dimensional integer bin key.
         * @endcond
         */
        auto bin=[](const Point& p){return Bin{int64_t(std::floor(p.x/radius)),int64_t(std::floor(p.y/radius))};};
        for(const auto& p:points)if(std::isfinite(p.x)&&std::isfinite(p.y)&&std::isfinite(p.z)&&p.z>=o.keepHeight) {
            size_t i=index(p);
            if(selected[i]&&(selected[i]!=5||inSurfaceBand(result.surfaceBands.at(i),p))&&
                (selected[i]!=3||!walls||(!walls->isWallPoint(p)&&!walls->blocksSurface(result.supportX,result.supportY,p))))bins[bin(p)].push_back(&p);
        }
        for(const auto& p:points)if(std::isfinite(p.x)&&std::isfinite(p.y)&&std::isfinite(p.z)&&p.z>=o.keepHeight) {
            size_t i=index(p);if(selected[i]||blocked[i])continue;
            auto key=bin(p);std::vector<const Point*> neighbors;double nearest2=1e300;const Point* nearest=nullptr;
            for(int dx=-1;dx<=1;++dx)for(int dy=-1;dy<=1;++dy) {
                auto it=bins.find({key[0]+dx,key[1]+dy});if(it==bins.end())continue;
                for(const auto* q:it->second){double x=double(q->x)-p.x,y=double(q->y)-p.y,z=double(q->z)-p.z;
                    if(x*x+y*y>radius*radius)continue;
                    neighbors.push_back(q);double d=x*x+y*y+z*z;if(d<nearest2){nearest2=d;nearest=q;}
                }
            }
            if(neighbors.size()<6||nearest2>.2*.2)continue;
            if(walls&&(walls->isWallPoint(p)||walls->blocksSurface(nearest->x,nearest->y,p)))continue;
            Eigen::Vector3d mean=Eigen::Vector3d::Zero();
            for(const auto* q:neighbors)mean+=Eigen::Vector3d(q->x,q->y,q->z);
            mean/=double(neighbors.size());
            Eigen::Matrix2d cov=Eigen::Matrix2d::Zero();Eigen::Vector2d rhs=Eigen::Vector2d::Zero();
            for(const auto* q:neighbors){Eigen::Vector3d d=Eigen::Vector3d(q->x,q->y,q->z)-mean;cov+=d.head<2>()*d.head<2>().transpose();rhs+=d.head<2>()*d.z();}
            Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> eig(cov/double(neighbors.size()));
            if(eig.eigenvalues().minCoeff()<.001)continue;
            Eigen::Vector2d slope=cov.ldlt().solve(rhs);if(!slope.allFinite()||slope.norm()>2.)continue;
            double squared=0,maximum=0;
            for(const auto* q:neighbors){Eigen::Vector3d d=Eigen::Vector3d(q->x,q->y,q->z)-mean;double r=d.z()-slope.dot(d.head<2>());squared+=r*r;maximum=std::max(maximum,std::abs(r));}
            Eigen::Vector3d target=Eigen::Vector3d(p.x,p.y,p.z)-mean;
            if(std::sqrt(squared/neighbors.size())>.06||maximum>.12||std::abs(target.z()-slope.dot(target.head<2>()))>.1)continue;
            result.fringePoints.insert({p.x,p.y,p.z});
            result.fringeFootprint.insert({int64_t(std::floor(p.x/RoiResult::fringeSpacing)),int64_t(std::floor(p.y/RoiResult::fringeSpacing))});
        }
        for(const auto& p:result.fringePoints){Point q{p[0],p[1],p[2]};selected[index(q)]=4;}
    }
    excludeNeighbors(points,o,result,supported,blocked,measured,top,selected);
    result.mask=std::move(selected);
    refreshRoiStatistics(points,result,o.keepHeight);
    return result;
}
/**
 * @cond IMPLEMENTATION_NOTES
 * @brief 依現有 ROI 重算面積、邊界與實測包圍範圍。 / Recompute area, boundaries and measured bounds from the current ROI.
 * @param[in] points 完整來源點雲（m），保留供幾何限制，不受預覽抽樣影響。 / Full source cloud (m), retained for geometric constraints and independent of preview sampling.
 * @param[in,out] result 既有 ROI，更新統計與邊界。 / Existing ROI whose statistics and boundary are refreshed.
 * @param[in] keepHeight 納入料堆的最低離地高度（m）。 / Minimum retained pile height above ground (m).
 * @par 輸出與副作用 / Output and effects
 * 無回傳值；輸出為上述原地資料更新或物件／繪圖狀態變更。 / No return value; output is the in-place data or object/rendering state update described above.
 * @endcond
 */
void refreshRoiStatistics(const std::vector<Point>& points,RoiResult& result,double keepHeight) {
    size_t w=result.width,h=result.height;double step=result.cellSize;
    result.area=0;result.missingArea=0;result.pointCount=0;result.boundary.clear();result.low={};result.high={};
    std::vector<unsigned char> measured(w*h);
    for(const auto& p:points)if(std::isfinite(p.x)&&std::isfinite(p.y)) {
        double x=std::floor((p.x-result.x0)/step),y=std::floor((p.y-result.y0)/step);
        if(x>=0&&y>=0&&x<double(w)&&y<double(h))measured[size_t(y)*w+size_t(x)]=1;
    }
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 查詢重建輪廓用的 ROI 及細格成員資格。 / Query ROI and fine-cell membership for boundary reconstruction.
     * @param[in] x X 座標（m）。 / X coordinate (m).
     * @param[in] y Y 座標（m）。 / Y coordinate (m).
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return true 表示該位置在有效占地內。 / True inside the active footprint.
     * @endcond
     */
    auto inside=[&](double x,double y){
        double ix=std::floor((x-result.x0)/step),iy=std::floor((y-result.y0)/step);
        if(ix<0||iy<0||ix>=double(w)||iy>=double(h))return false;
        if(result.islandFootprint.count({int64_t(std::floor(x/RoiResult::fringeSpacing)),int64_t(std::floor(y/RoiResult::fringeSpacing))}))return true;
        auto value=result.mask[size_t(iy)*w+size_t(ix)];
        if(value==4)return result.fringeFootprint.count({int64_t(std::floor(x/RoiResult::fringeSpacing)),int64_t(std::floor(y/RoiResult::fringeSpacing))})!=0;
        return value!=0;
    };
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 分割方格邊緣並僅輸出占地外邊界。 / Subdivide square edges and emit only exposed footprint boundaries.
     * @param[in] x X 座標（m）。 / X coordinate (m).
     * @param[in] y Y 座標（m）。 / Y coordinate (m).
     * @param[in] size 方格邊長（m）。 / Square side length (m).
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @par 輸出與副作用 / Output and effects
     * 無回傳值；依上述功能更新捕獲的容器、狀態或繪圖輸出。 / No return value; updates captured containers, state or rendering as described above.
     * @endcond
     */
    auto outline=[&](double x,double y,double size){
        int pieces=result.fringeFootprint.empty()?1:std::max(1,int(std::ceil(size/RoiResult::fringeSpacing)));
        double eps=std::min(.001,size*.01);
        /**
         * @cond LOCAL_CALLBACKS
         * @brief 追加顯示輪廓的邊線，保留幾何座標。 / Append outline edges while preserving geometric coordinates.
         * @param[in] ax 線段起點 X（m）。 / Segment start X (m).
         * @param[in] ay 線段起點 Y（m）。 / Segment start Y (m).
         * @param[in] bx 線段終點 X（m）。 / Segment end X (m).
         * @param[in] by 線段終點 Y（m）。 / Segment end Y (m).
         * @param[in] nx 外側單位法向 X。 / Outward unit normal X.
         * @param[in] ny 外側單位法向 Y。 / Outward unit normal Y.
         * @par 輸入與捕獲 / Input and captures
         * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
         * @par 輸出與副作用 / Output and effects
         * 無回傳值；依上述功能更新捕獲的容器、狀態或繪圖輸出。 / No return value; updates captured containers, state or rendering as described above.
         * @endcond
         */
        auto edge=[&](double ax,double ay,double bx,double by,double nx,double ny){
            for(int k=0;k<pieces;++k){double t=double(k)/pieces,u=double(k+1)/pieces,m=(t+u)/2;
                if(!inside(ax+(bx-ax)*m+nx*eps,ay+(by-ay)*m+ny*eps))
                    result.boundary.push_back({float(ax+(bx-ax)*t),float(ay+(by-ay)*t),float(ax+(bx-ax)*u),float(ay+(by-ay)*u)});
            }
        };
        edge(x,y,x,y+size,-1,0);edge(x+size,y,x+size,y+size,1,0);
        edge(x,y,x+size,y,0,-1);edge(x,y+size,x+size,y+size,0,1);
    };
    for(size_t y=0;y<h;++y)for(size_t x=0;x<w;++x) {
        size_t i=y*w+x;if(!result.mask[i]||result.mask[i]==4)continue;
        result.area+=step*step;
        if(!measured[i]){result.mask[i]=2;result.missingArea+=step*step;}
        outline(result.x0+x*step,result.y0+y*step,step);
    }
    for(const auto& key:result.fringeFootprint){
        double x=key[0]*RoiResult::fringeSpacing,y=key[1]*RoiResult::fringeSpacing;
        double ix=std::floor((x+RoiResult::fringeSpacing*.5-result.x0)/step),iy=std::floor((y+RoiResult::fringeSpacing*.5-result.y0)/step);
        if(ix<0||iy<0||ix>=double(w)||iy>=double(h)||result.mask[size_t(iy)*w+size_t(ix)]!=4)continue;
        result.area+=RoiResult::fringeSpacing*RoiResult::fringeSpacing;
        outline(x,y,RoiResult::fringeSpacing);
    }
    for(const auto& key:result.islandFootprint) {
        double x=key[0]*RoiResult::fringeSpacing,y=key[1]*RoiResult::fringeSpacing;
        double ix=std::floor((x+.05-result.x0)/step),iy=std::floor((y+.05-result.y0)/step);
        if(ix<0||iy<0||ix>=double(w)||iy>=double(h))continue;
        auto value=result.mask[size_t(iy)*w+size_t(ix)];
        if(value&&!(value==4&&!result.fringeFootprint.count(key)))continue;
        result.area+=.01;
        outline(x,y,RoiResult::fringeSpacing);
    }
    result.valid=true;
    for(const auto& p:points)if(p.z>=keepHeight&&result.contains(p)) {
        if(!result.pointCount)result.low=result.high=p;
        ++result.pointCount;
        result.low={std::min(result.low.x,p.x),std::min(result.low.y,p.y),std::min(result.low.z,p.z)};
        result.high={std::max(result.high.x,p.x),std::max(result.high.y,p.y),std::max(result.high.z,p.z)};
    }
    if(!result.pointCount){result.valid=false;result.error="ROI 內沒有可保留點";}
}
