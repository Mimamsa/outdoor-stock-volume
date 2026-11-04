/**
 * @file mesh_volume.cpp
 * @brief XY Delaunay 三角網格體積積分。 / XY Delaunay triangle-mesh volume integration.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#include "volume.h"
#include <libqhull_r/qhull_ra.h>
#include <array>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <memory>

/**
 * @cond IMPLEMENTATION_NOTES
 * @brief 將 XY Delaunay 三角面的投影面積乘平均頂點高度積分。 / Integrate XY Delaunay triangles using projected area and mean vertex height.
 * @param[in] measured 完整保留實測點（m）；非預覽抽樣，來源不變。 / Full retained observations (m), not preview samples; unchanged.
 * @param[in] local 局部補償點（m），來源不變。 / Local estimates (m), unchanged.
 * @param[in] model 模型補償點（m），來源不變。 / Model estimates (m), unchanged.
 * @param[in] maxEdge 三角形邊長上限（m）；長邊面直接略過。 / Maximum triangle edge length (m); longer triangles are omitted.
 * @return 網格體積（m³）、面積（m²）及面數；三角化失敗或無有效面時附 error。 / Mesh volume (m³), area (m²) and triangle counts; error on failed or empty triangulation.
 * @endcond
 */
MeshVolumeResult calculateMeshVolume(const std::vector<Point>& measured,
    const std::vector<Point>& local,const std::vector<Point>& model,double maxEdge) {
    MeshVolumeResult result;result.maxEdge=maxEdge;
    if(!std::isfinite(maxEdge)||maxEdge<=0||maxEdge>10){result.error="無效三角網格最長邊設定";return result;}
    /** @brief 單格的量測／累積統計暫存。 / Per-cell measurements or accumulated statistics. */
    struct Cell {double sum=0;size_t count=0;};
    std::map<std::pair<float,float>,Cell> unique;
    for(const auto* points:{&measured,&local,&model})for(const auto& p:*points) {
        if(!std::isfinite(p.x)||!std::isfinite(p.y)||!std::isfinite(p.z)||std::abs(double(p.x))>1e12||std::abs(double(p.y))>1e12){++result.invalidPoints;continue;}
        auto& cell=unique[{p.x,p.y}];cell.sum+=std::max(0.,double(p.z));++cell.count;
        if(unique.size()>1000000){result.error="三角網格超過 100 萬 XY 頂點上限，未抽樣計算";return result;}
    }
    result.vertices=unique.size();
    if(unique.size()<3){result.error="三角網格至少需要三個不同 XY 頂點";return result;}
    std::vector<std::array<double,3>> vertices;vertices.reserve(unique.size());
    std::vector<coordT> xy;xy.reserve(unique.size()*2);
    const double x0=unique.begin()->first.first,y0=unique.begin()->first.second;
    for(const auto& entry:unique) {
        double x=double(entry.first.first)-x0,y=double(entry.first.second)-y0,z=entry.second.sum/entry.second.count;
        vertices.push_back({x,y,z});xy.push_back(x);xy.push_back(y);
    }
    std::unique_ptr<FILE,decltype(&std::fclose)> log(std::tmpfile(),std::fclose);
    if(!log){result.error="無法建立三角化診斷暫存檔";return result;}
    qhT context;qhT* qh=&context;qh_zero(qh,log.get());
    /** @brief Qhull 資源的區域生命週期守衛。 / Scope guard for Qhull resources. */
    struct Cleanup {qhT* qh;
        /**
         * @brief 釋放 Qhull 長短期記憶體，包含提早返回路徑。 / Free Qhull allocations, including early-return paths.
         * @par 輸入 / Input
         * 已初始化的 qh context，透過本物件成員傳入。 / Initialized qh context held by this object.
         * @par 輸出與副作用 / Output and effects
         * 無回傳值；釋放 context 所持有的記憶體。 / No return value; releases context-owned allocations.
         */
        ~Cleanup(){qh_freeqhull(qh,!qh_ALL);int count=0,bytes=0;qh_memfreeshort(qh,&count,&bytes);}} cleanup{qh};
    char flags[]="qhull d Qbb Qt Qc Qz";
    if(qh_new_qhull(qh,2,int(vertices.size()),xy.data(),False,flags,log.get(),log.get())) {
        result.error="XY 三角化失敗：量測可能共線或幾何退化";return result;
    }
    facetT* facet;vertexT* vertex;vertexT** vertexp;
    FORALLfacets {
        if(facet->upperdelaunay)continue;
        std::array<int,3> ids{};int count=0;bool finite=true;
        FOREACHvertex_(facet->vertices) {
            int id=qh_pointid(qh,vertex->point);
            if(id<0||size_t(id)>=vertices.size()||count>=3){finite=false;break;}
            ids[size_t(count++)]=id;
        }
        if(!finite||count!=3)continue;
        const auto& a=vertices[size_t(ids[0])];const auto& b=vertices[size_t(ids[1])];const auto& c=vertices[size_t(ids[2])];
        /**
         * @cond LOCAL_CALLBACKS
         * @brief 計算 XY 三角邊長平方，避免不必要開根號。 / Compute squared XY edge length without a square root.
         * @param[in] p 輸入點或點雲（m）。 / Input point or point cloud (m).
         * @param[in] q 另一端點座標（m）。 / Other endpoint coordinates (m).
         * @par 輸入與捕獲 / Input and captures
         * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
         * @return 邊長平方（m²）。 / Squared edge length (m²).
         * @endcond
         */
        auto edge2=[](const auto& p,const auto& q){double x=p[0]-q[0],y=p[1]-q[1];return x*x+y*y;};
        if(std::max({edge2(a,b),edge2(b,c),edge2(c,a)})>maxEdge*maxEdge){++result.rejectedTriangles;continue;}
        double area=.5*std::abs((b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]));
        if(area<=0)continue;
        result.coveredArea+=area;result.volume+=area*(a[2]+b[2]+c[2])/3.;++result.triangles;
    }
    if(!result.triangles){result.error="沒有通過最長邊限制的有效三角面";return result;}
    result.meanHeight=result.volume/result.coveredArea;result.valid=true;return result;
}
