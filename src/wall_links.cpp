/**
 * @file wall_links.cpp
 * @brief 有幾何及料堆支撐的有限牆端點補接。 / Finite wall-endpoint linking with geometric and pile support.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#include "walls.h"
#include <Eigen/Core>
#include <algorithm>
#include <cmath>
#include <limits>

namespace {
using V=Eigen::Vector2d;
/**
 * @brief 計算二維有向叉積，用於方向及交點判斷。 / Compute the signed 2-D cross product for orientation and intersection tests.
 * @param[in] a 第一個幾何點或線段起點（m）。 / First geometric point or segment start (m).
 * @param[in] b 第二個幾何點或線段終點（m）。 / Second geometric point or segment end (m).
 * @return 有向叉積（m²），正負表示旋轉方向。 / Signed cross product (m²), indicating orientation.
 */
double cross(const V& a,const V& b){return a.x()*b.y()-a.y()*b.x();}
/**
 * @brief 計算點至有限線段的最短距離。 / Compute shortest distance from a point to a finite segment.
 * @param[in] p 輸入幾何點（m）。 / Input geometric point (m).
 * @param[in] a 第一個幾何點或線段起點（m）。 / First geometric point or segment start (m).
 * @param[in] b 第二個幾何點或線段終點（m）。 / Second geometric point or segment end (m).
 * @return 最短距離（m）。 / Shortest distance (m).
 */
double pointSegment(const V& p,const V& a,const V& b) {
    V d=b-a;double length=d.squaredNorm();if(length<1e-9)return (p-a).norm();
    return (p-(a+std::clamp((p-a).dot(d)/length,0.,1.)*d)).norm();
}
/**
 * @brief 檢查兩有限線段是否在端點之外相交。 / Check whether finite segments intersect in their interiors.
 * @param[in] a 第一個幾何點或線段起點（m）。 / First geometric point or segment start (m).
 * @param[in] b 第二個幾何點或線段終點（m）。 / Second geometric point or segment end (m).
 * @param[in] c 第三個幾何點或另一線段起點（m）。 / Third geometric point or second-segment start (m).
 * @param[in] d 另一線段終點（m）。 / Second-segment end (m).
 * @return true 表示內部交叉。 / True for an interior intersection.
 */
bool intersectsInterior(const V& a,const V& b,const V& c,const V& d) {
    V u=b-a,v=d-c;double denominator=cross(u,v);if(std::abs(denominator)<1e-9)return false;
    double t=cross(c-a,v)/denominator,s=cross(c-a,u)/denominator;
    return t>.02&&t<.98&&s>.02&&s<.98;
}
/** @brief 實測牆段端點、向外方向及可用狀態。 / Observed wall endpoint, outward direction and availability. */
struct End {V point,direction;size_t run;bool available=true;};
/** @brief 牆端點補接候選及其代價、長度（m）。 / Wall-endpoint link candidate, cost and length (m). */
struct Candidate {size_t a,b;double score,length;V corner=V::Zero();bool bent=false;};
}
/**
 * @cond IMPLEMENTATION_NOTES
 * @brief 以有限直線補接有幾何及料堆支撐的牆端點。 / Connect wall endpoints with finite inferred segments supported by geometry and pile evidence.
 * @param[in,out] report 牆報告，更新推估牆片、索引、輪廓與統計，不刪量測。 / Wall report; inferred strips, index, outlines and statistics updated without deleting measurements.
 * @param[in] o 此階段設定；長度為公尺，角度另註。 / Stage options; lengths in meters unless otherwise specified.
 * @param[in] pileSupport 地面歸零料堆支撐（m）；空集合只允許同線延續。 / Ground-aligned pile support (m); empty permits only collinear continuation.
 * @par 輸出與副作用 / Output and effects
 * 無回傳值；輸出為上述原地資料更新或物件／繪圖狀態變更。 / No return value; output is the in-place data or object/rendering state update described above.
 * @endcond
 */
void connectWallEndpoints(WallReport& report,const WallOptions& o,const std::vector<Point>& pileSupport) {
    // 支援重跑：推估不作為下一輪連接證據，實測空間索引保持不變。
    // Recompute from observed runs only; inferred strips never become evidence for further guesses.
    if(report.inferredCount) {
        std::vector<size_t> remap(report.strips.size(),std::numeric_limits<size_t>::max());
        size_t count=0;
        for(size_t i=0;i<report.strips.size();++i)if(!report.strips[i].inferred)remap[i]=count++;
        for(auto& entry:report.spatialIndex) {
            std::vector<size_t> retained;
            for(size_t id:entry.second)if(id<remap.size()&&remap[id]!=std::numeric_limits<size_t>::max())retained.push_back(remap[id]);
            entry.second=std::move(retained);
        }
        report.strips.erase(std::remove_if(report.strips.begin(),report.strips.end(),
        /**
         * @cond LOCAL_CALLBACKS
         * @brief 辨識舊推估牆片，以便重新補接。 / Identify old inferred strips before rebuilding wall links.
         * @param[in] s 有限牆片。 / Finite wall strip.
         * @par 輸入與捕獲 / Input and captures
         * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
         * @return 推估牆片回傳 true。 / True for inferred strips.
         * @endcond
         */
        [](const WallStrip& s){return s.inferred;}),report.strips.end());
    }
    report.inferredCount=0;report.inferredLength=0;report.inferredOutlines.clear();
    if(!o.enabled||!o.connectGaps)return;
    if(!std::isfinite(o.maxGap)||o.maxGap<1||o.maxGap>150){report.error="牆面補接長度須為 1..150 m";return;}
    std::vector<End> ends;
    for(size_t i=0;i<report.runs.size();++i) {
        const auto& r=report.runs[i];V a(r.line[0],r.line[1]),b(r.line[2],r.line[3]);
        if(!a.allFinite()||!b.allFinite()||(b-a).norm()<2)continue;
        V direction=(b-a).normalized();ends.push_back({a,-direction,i,true});ends.push_back({b,direction,i,true});
    }
    for(size_t i=0;i<ends.size();++i)for(size_t j=0;j<ends.size();++j)if(i!=j&&ends[i].run!=ends[j].run) {
        const auto& a=ends[i];const auto& b=ends[j];double distance=(a.point-b.point).norm();
        // 端點落在另一實測牆內部，或已在轉角相接，不視為開放端點。
        // Endpoints already inside another observed run or joined at a corner are not open ends.
        const auto& run=report.runs[b.run];V first(run.line[0],run.line[1]),last(run.line[2],run.line[3]);
        double projection=(a.point-first).dot((last-first).normalized());
        if(pointSegment(a.point,first,last)<.6&&projection>.75&&projection<(last-first).norm()-.75)ends[i].available=false;
        if(distance<.75&&a.direction.dot(b.direction)<.95)ends[i].available=false;
        // 去除幾乎重疊、同方向的重複端點，只保留支撐較長者。
        // Suppress duplicate same-direction endpoints, keeping the better-supported run.
        if(distance<.75&&a.direction.dot(b.direction)>.98) {
            const auto& own=report.runs[a.run];double ownLength=std::hypot(own.line[2]-own.line[0],own.line[3]-own.line[1]);
            double otherLength=(last-first).norm();
            if(otherLength>ownLength+.01||(std::abs(otherLength-ownLength)<=.01&&j<i))ends[i].available=false;
        }
    }
    // 保留同序高度，以免初步 ROI 外溢的低處環境點阻止有充分幾何證據的續接。
    // Keep matching heights so low environmental leakage in the preliminary ROI cannot veto strong continuations.
    std::vector<double> supportHeights;
    std::vector<V> support;support.reserve(std::min<size_t>(4000,pileSupport.size()));
    size_t sampleCount=std::min<size_t>(4000,pileSupport.size());
    for(size_t i=0;i<sampleCount;++i){const auto& p=pileSupport[i*pileSupport.size()/sampleCount];if(std::isfinite(p.x)&&std::isfinite(p.y)&&std::isfinite(p.z)&&p.z>.2){support.emplace_back(p.x,p.y);supportHeights.push_back(p.z);}}
    V center=V::Zero();double radius=0;
    if(!support.empty()){for(const auto& p:support)center+=p;center/=double(support.size());for(const auto& p:support)radius=std::max(radius,(p-center).norm());}
    std::vector<Candidate> candidates;
    constexpr double cos15=.965925826,sin20=.342020143;
    for(size_t i=0;i<ends.size();++i)if(ends[i].available)for(size_t j=i+1;j<ends.size();++j)if(ends[j].available&&ends[i].run!=ends[j].run) {
        const auto& a=ends[i];const auto& b=ends[j];V delta=b.point-a.point;double gap=delta.norm();if(gap<1||gap>o.maxGap)continue;
        V direction=delta/gap;double alignA=a.direction.dot(direction),alignB=b.direction.dot(-direction);
        bool continuation=alignA>cos15&&alignB>cos15&&std::abs(cross(a.direction,delta))<=1.&&std::abs(cross(b.direction,delta))<=1.;
        // 同向的兩側牆終端可形成缺失端牆；需足夠單側料堆支撐，不能任意把端點全配對。
        // Parallel outward terminals can imply a missing end wall only with adequate one-sided pile evidence.
        bool closure=a.direction.dot(b.direction)>cos15&&std::abs(alignA)<sin20&&std::abs(alignB)<sin20&&support.size()>=100;
        if(closure) {
            /**
             * @cond LOCAL_CALLBACKS
             * @brief 取得同一實測牆段的另一端點。 / Get the opposite endpoint of an observed wall run.
             * @param[in] endpoint 目前牆段端點及所屬牆段索引。 / Current endpoint and its wall-run index.
             * @par 輸入與捕獲 / Input and captures
             * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
             * @return 另一端點 XY（m）。 / Opposite endpoint XY (m).
             * @endcond
             */
            auto opposite=[&](const End& endpoint){const auto& r=report.runs[endpoint.run];V first(r.line[0],r.line[1]),last(r.line[2],r.line[3]);return (endpoint.point-first).norm()<(endpoint.point-last).norm()?last:first;};
            V otherA=opposite(a),otherB=opposite(b);int supported=0;
            for(int k=1;k<=9;++k){V p=otherA+(otherB-otherA)*(double(k)/10);bool found=false;
                for(size_t run=0;run<report.runs.size();++run)if(run!=a.run&&run!=b.run) {
                    const auto& r=report.runs[run];
                    if(pointSegment(p,{r.line[0],r.line[1]},{r.line[2],r.line[3]})<1.5){found=true;break;}
                }
                supported+=found;
            }
            closure=supported>=6; // 已見另一端橫牆，才推估缺失端牆。 / Require observed opposite end-wall evidence.
        }
        // 平緩轉折必須由兩條實測牆的向外射線交會支持，不能只放寬橫向偏差。
        // A shallow bend requires intersecting outward observed-wall rays, not a relaxed lateral tolerance.
        bool bent=false;V corner=V::Zero();double length=gap;
        const auto& runA=report.runs[a.run];const auto& runB=report.runs[b.run];
        double lengthA=std::hypot(runA.line[2]-runA.line[0],runA.line[3]-runA.line[1]);
        double lengthB=std::hypot(runB.line[2]-runB.line[0],runB.line[3]-runB.line[1]);
        if(!continuation&&!closure&&lengthA>=5&&lengthB>=5&&support.size()>=100&&alignA>cos15&&alignB>cos15&&a.direction.dot(-b.direction)>.939692621) {
            double denominator=cross(a.direction,b.direction);
            if(std::abs(denominator)>1e-6) {
                double da=cross(delta,b.direction)/denominator,db=cross(delta,a.direction)/denominator;
                corner=a.point+da*a.direction;
                bent=da>=std::max(1.,gap*.05)&&db>=std::max(1.,gap*.05)&&da+db<=o.maxGap&&
                    pointSegment(corner,a.point,b.point)<=gap*.1;
                if(bent)length=da+db;
            }
        }
        if(!continuation&&!closure&&!bent)continue;
        const auto& first=report.runs[a.run];const auto& second=report.runs[b.run];
        if(std::min(first.z1,second.z1)-std::max(first.z0,second.z0)<.5)continue;
        if(!support.empty()) {
            if(pointSegment(center,a.point,b.point)>radius+10)continue;
            size_t positive=0,negative=0;
            for(const auto& p:support){double side=cross(direction,p-a.point);if(side>.75)++positive;else if(side<-.75)++negative;}
            if(positive+negative<support.size()/2)continue;
            const double fraction=double(std::max(positive,negative))/double(std::max<size_t>(1,positive+negative));
            if(fraction<.97) {
                // 僅在幾乎同線的續接啟用第二種證據；缺失端牆仍使用原本的全部支撐規則。
                // Only near-exact continuations may use elevated evidence; end-wall closures keep the original test.
                // 兩端各偏轉 <=5°、橫偏 <=0.25 m，且全部支撐至少 80% 同側。
                // Both ends must align within 5 degrees / 0.25 m, with >=80% raw one-sided support.
                const double lateral=std::max(std::abs(cross(a.direction,delta)),std::abs(cross(b.direction,delta)));
                if(!continuation||alignA<.996194698||alignB<.996194698||lateral>.25||fraction<.8)continue;
                size_t highPositive=0,highNegative=0;
                // 高於兩端實測上緣 0.25 m 的支撐，較不易混入低處道路／環境點。
                // Evidence above both observed upper edges by 0.25 m is less affected by low roads/environment.
                const double top=std::max(first.z1,second.z1)+.25;
                for(size_t k=0;k<support.size();++k)if(supportHeights[k]>top) {
                    double side=cross(direction,support[k]-a.point);
                    if(side>.75)++highPositive;else if(side<-.75)++highNegative;
                }
                const size_t highCount=highPositive+highNegative;
                const size_t sameSide=positive>=negative?highPositive:highNegative;
                // 至少 100 點且占全部樣本 >=10%，其中 >=97% 必須支持原來相同的一側。
                // Require >=100 points and >=10% of all samples, with >=97% on the original majority side.
                if(highCount<100||highCount*10<support.size()||double(sameSide)/double(highCount)<.97)continue;
            }
        }
        std::vector<V> path{a.point};if(bent)path.push_back(corner);path.push_back(b.point);
        bool crosses=false;
        // 只檢查各有限推估段附近，避免把短段無限延伸後誤切遠處料面。
        // Test each finite inferred leg locally; its infinite extension must not veto distant pile surfaces.
        if(bent) {
            size_t positive=0,negative=0;
            for(const auto& p:support){double side=cross(direction,p-a.point);positive+=side>.75;negative+=side<-.75;}
            const bool positiveSide=positive>=negative;
            for(size_t leg=1;leg<path.size();++leg) {
                V d=path[leg]-path[leg-1];double span=d.norm();d/=span;size_t same=0,opposite=0;
                for(const auto& p:support){V q=p-path[leg-1];double along=q.dot(d),side=cross(d,q);
                    if(along<-.75||along>span+.75||std::abs(side)<=.75||std::abs(side)>std::max(5.,gap*.5))continue;
                    if((side>0)==positiveSide)++same;else ++opposite;
                }
                if(opposite>=3&&(same+opposite<20||double(same)/double(same+opposite)<.97)){crosses=true;break;}
            }
        }
        for(size_t leg=1;leg<path.size()&&!crosses;++leg)for(const auto& run:report.runs)
            if(intersectsInterior(path[leg-1],path[leg],{run.line[0],run.line[1]},{run.line[2],run.line[3]})){crosses=true;break;}
        if(crosses)continue;
        int covered=0;
        for(int k=1;k<=9;++k){V p=a.point+delta*(double(k)/10);
            if(bent){double along=length*double(k)/10,firstLength=(corner-a.point).norm();
                if(along<=firstLength)p=a.point+(corner-a.point)*(along/firstLength);
                else p=corner+(b.point-corner)*((along-firstLength)/(length-firstLength));
            }
            bool found=false;for(const auto& run:report.runs)if(pointSegment(p,{run.line[0],run.line[1]},{run.line[2],run.line[3]})<.5){found=true;break;}covered+=found;
        }
        if(covered>=7)continue;
        candidates.push_back({i,j,length+(continuation?0:bent?500:1000)+(continuation?10*(2-alignA-alignB):0),length,corner,bent});
    }
    std::sort(candidates.begin(),candidates.end(),
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 依補接代價及端點索引穩定排序候選牆線。 / Order wall-link candidates by cost and endpoint indices.
     * @param[in] a 比較或判斷用的輸入值，型別見函數簽章。 / Input value for comparison or membership; see signature for type.
     * @param[in] b 比較或判斷用的輸入值，型別見函數簽章。 / Input value for comparison or membership; see signature for type.
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 第一候選優先時為 true。 / True if the first candidate has priority.
     * @endcond
     */
    [](const Candidate& a,const Candidate& b){if(a.score!=b.score)return a.score<b.score;if(a.a!=b.a)return a.a<b.a;return a.b<b.b;});
    std::vector<std::pair<V,V>> accepted;
    for(const auto& candidate:candidates) {
        auto& a=ends[candidate.a];auto& b=ends[candidate.b];if(!a.available||!b.available)continue;
        std::vector<V> path{a.point};if(candidate.bent)path.push_back(candidate.corner);path.push_back(b.point);
        bool crossing=false;for(size_t leg=1;leg<path.size();++leg)for(const auto& edge:accepted)
            if(intersectsInterior(path[leg-1],path[leg],edge.first,edge.second)){crossing=true;break;}
        if(crossing)continue;
        for(size_t leg=1;leg<path.size();++leg) {
            const V& start=path[leg-1];const V& finish=path[leg];
            V direction=(finish-start).normalized(),normal(-direction.y(),direction.x());
            double d=-normal.dot(start),t0=direction.dot(start),t1=direction.dot(finish);
            const auto& r0=report.runs[a.run];const auto& r1=report.runs[b.run];
            double z0=std::max(r0.z0,r1.z0),z1=std::min(r0.z1,r1.z1);
            // WallStrip 的切向為 (-ny,nx)，故與上述 direction 方向相反。
            // WallStrip tangent (-ny,nx) is opposite to direction above.
            WallStrip strip{{normal.x(),normal.y(),0,d},-std::max(t0,t1),-std::min(t0,t1),z0,z1,true};
            size_t id=report.strips.size();report.strips.push_back(strip);
            double xmin=std::min(start.x(),finish.x())-1,xmax=std::max(start.x(),finish.x())+1;
            double ymin=std::min(start.y(),finish.y())-1,ymax=std::max(start.y(),finish.y())+1;
            for(long long x=static_cast<long long>(std::floor(xmin/2));x<=static_cast<long long>(std::floor(xmax/2));++x)
                for(long long y=static_cast<long long>(std::floor(ymin/2));y<=static_cast<long long>(std::floor(ymax/2));++y)report.spatialIndex[{x,y}].push_back(id);
            /**
             * @cond LOCAL_CALLBACKS
             * @brief 追加顯示輪廓的邊線，保留幾何座標。 / Append outline edges while preserving geometric coordinates.
             * @param[in] p 輸入點或點雲（m）。 / Input point or point cloud (m).
             * @param[in] zp 起點高度（m）。 / Start height (m).
             * @param[in] q 另一端點座標（m）。 / Other endpoint coordinates (m).
             * @param[in] zq 終點高度（m）。 / End height (m).
             * @par 輸入與捕獲 / Input and captures
             * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
             * @par 輸出與副作用 / Output and effects
             * 無回傳值；依上述功能更新捕獲的容器、狀態或繪圖輸出。 / No return value; updates captured containers, state or rendering as described above.
             * @endcond
             */
            auto edge=[&](const V& p,double zp,const V& q,double zq){report.inferredOutlines.push_back({float(p.x()),float(p.y()),float(zp),float(q.x()),float(q.y()),float(zq)});};
            edge(start,z0,finish,z0);edge(start,z1,finish,z1);edge(start,z0,start,z1);edge(finish,z0,finish,z1);
            ++report.inferredCount;report.inferredLength+=(finish-start).norm();
            accepted.emplace_back(start,finish);
        }
        a.available=b.available=false;
    }
}
