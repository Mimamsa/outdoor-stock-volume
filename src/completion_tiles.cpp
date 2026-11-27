/** @file completion_tiles.cpp
 * @brief 凍結支點的細補償分塊與核心提交。 / Frozen-anchor fine-completion tiling and core commits.
 */
#include "completion_tiles.h"
#include "roi.h"
#include <algorithm>
#include <cmath>

/**
 * @cond IMPLEMENTATION_NOTES
 * @brief 大範圍以帶重疊支撐的分塊執行細補償，小範圍沿用單次求解。
 * Run fine completion in haloed tiles for large domains; retain single-pass behavior for small domains.
 * @param[in] points 完整來源量測（m），不修改。 / Full source observations (m), unchanged.
 * @param[in] roi 全域 ROI；分塊只更動複本的包圍範圍。 / Global ROI; only copied bounds are changed.
 * @param[in,out] result 補償結果，附加各塊核心內的新點及相應統計。 / Completion result receiving new core points and statistics.
 * @param[in] halo 支撐重疊寬度（m），大洞需包含最大支撐距離。 / Support overlap (m); large holes need the full support distance.
 * @param[in] stage 統計分類。 / Statistics category.
 * @param[in] complete 使用凍結量測及支點、僅附加補點的細補償回呼。 / Append-only fine solver using frozen observations and anchors.
 * @par 輸出與副作用 / Output and effects
 * 無回傳值；不以本階段新點作其他塊支點，核心半開區間避免重複提交。
 * No return value; stage outputs never seed other tiles, and half-open cores prevent duplicate commits.
 * @endcond
 */
void runFineCompletion(const std::vector<Point>& points,const RoiResult& roi,CompletionResult& result,
    double halo,FineCompletionStage stage,
    const std::function<void(const std::vector<Point>&,const RoiResult&,CompletionResult&)>& complete) {
    const double x0=std::floor(std::min(roi.low.x,result.low.x)/.1)*.1-1;
    const double y0=std::floor(std::min(roi.low.y,result.low.y)/.1)*.1-1;
    const double x1=std::max(roi.high.x,result.high.x)+1.,y1=std::max(roi.high.y,result.high.y)+1.;
    const double width=std::ceil((x1-x0)/.1)+1,height=std::ceil((y1-y0)/.1)+1;
    if(!std::isfinite(width)||!std::isfinite(height)||width*height<=1000000){complete(points,roi,result);return;}
    // 每個配置的細格網仍小於 100 萬格；較大的支撐重疊會縮小核心。
    // Every allocated fine grid remains below one million cells; larger halos shrink the core.
    halo=std::max(2.,halo);const double core=std::min(40.,90.-2*halo);
    QString& error=stage==FineCompletionStage::Small?result.smallGapError:
        stage==FineCompletionStage::Large?result.largeGapError:result.wallSeamError;
    if(core<5||!std::isfinite(core)||std::ceil((x1-x0)/core)*std::ceil((y1-y0)/core)>256){
        error="細補償分塊超出資源上限，保留既有曲面";return;
    }
    // 單階段快照：避免跨塊連鎖生長，保留量測／局部／模型來源區別。
    // Snapshot one stage to prevent chained growth across tiles and preserve provenance.
    const auto frozenLocal=result.local,frozenModel=result.model;
    const auto frozenRanges=result.modelHeightRange;
    for(double cy=y0;cy<y1;cy+=core)for(double cx=x0;cx<x1;cx+=core) {
        const double right=std::min(cx+core,x1),top=std::min(cy+core,y1);
        const double leftHalo=cx-halo,rightHalo=right+halo,bottomHalo=cy-halo,topHalo=top+halo;
        /** @cond LOCAL_CALLBACKS
         * @brief 查詢凍結支點是否位於分塊含重疊範圍。 / Test membership in the haloed tile.
         * @param[in] p 候選支點（m）。 / Candidate anchor (m).
         * @return true 表示可作本塊支撐。 / True if usable as tile support.
         * @endcond
         */
        auto near=[&](const Point& p){return p.x>=leftHalo&&p.x<rightHalo&&p.y>=bottomHalo&&p.y<topHalo;};
        CompletionResult tile;
        for(const auto& p:frozenLocal)if(near(p))tile.local.push_back(p);
        for(size_t i=0;i<frozenModel.size();++i)if(near(frozenModel[i])){
            tile.model.push_back(frozenModel[i]);
            tile.modelHeightRange.push_back(i<frozenRanges.size()?frozenRanges[i]:std::array<float,2>{frozenModel[i].z,frozenModel[i].z});
        }
        std::vector<Point> measured;for(const auto& p:points)if(near(p))measured.push_back(p);
        if(measured.empty()&&tile.local.empty()&&tile.model.empty())continue;
        RoiResult region=roi;region.low={float(leftHalo),float(bottomHalo),roi.low.z};
        region.high={float(rightHalo),float(topHalo),roi.high.z};tile.low=region.low;tile.high=region.high;
        const size_t localStart=tile.local.size(),modelStart=tile.model.size();
        complete(measured,region,tile);++result.fineTiles;
        const QString& tileError=stage==FineCompletionStage::Small?tile.smallGapError:
            stage==FineCompletionStage::Large?tile.largeGapError:tile.wallSeamError;
        if(!tileError.isEmpty())error=tileError;
        size_t localAdded=0,modelAdded=0;
        /** @cond LOCAL_CALLBACKS
         * @brief 只接受本塊核心的新點並更新總包圍範圍。 / Accept new core points and update global bounds.
         * @param[in] p 新推估點（m）。 / New estimated point (m).
         * @return true 表示可提交到全域結果。 / True if committed to the global result.
         * @endcond
         */
        auto inCore=[&](const Point& p){
            if(p.x<cx||p.x>=right||p.y<cy||p.y>=top)return false;
            result.low={std::min(result.low.x,p.x),std::min(result.low.y,p.y),std::min(result.low.z,p.z)};
            result.high={std::max(result.high.x,p.x),std::max(result.high.y,p.y),std::max(result.high.z,p.z)};
            return true;
        };
        for(size_t i=localStart;i<tile.local.size();++i)if(inCore(tile.local[i])){result.local.push_back(tile.local[i]);++localAdded;}
        for(size_t i=modelStart;i<tile.model.size();++i)if(inCore(tile.model[i])){
            result.model.push_back(tile.model[i]);result.modelHeightRange.push_back(tile.modelHeightRange[i]);++modelAdded;
        }
        if(stage==FineCompletionStage::Small){result.smallGapLocalPoints+=localAdded;result.smallGapModelPoints+=modelAdded;}
        else if(stage==FineCompletionStage::Large){result.largeGapPoints+=modelAdded;result.largeGapArea+=modelAdded*.01;if(modelAdded)result.largeGapPatches+=tile.largeGapPatches;}
        else result.wallSeamPoints+=modelAdded;
    }
}
