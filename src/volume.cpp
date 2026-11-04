/**
 * @file volume.cpp
 * @brief 0.1 m XY 柵格平均高度積分與體積報告。 / Volume reports and mean-height integration on 0.1 m XY cells.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#include "volume.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>

/**
 * @cond IMPLEMENTATION_NOTES
 * @brief 以 0.1×0.1 m XY 格的平均離地高度積分；空格不外推。 / Integrate mean above-ground heights in 0.1 by 0.1 m XY cells without extrapolating empty cells.
 * @param[in] measured 完整保留實測點（m）；非預覽抽樣，來源不變。 / Full retained observations (m), not preview samples; unchanged.
 * @param[in] local 局部補償點（m），來源不變。 / Local estimates (m), unchanged.
 * @param[in] model 模型補償點（m），來源不變。 / Model estimates (m), unchanged.
 * @return 體積（m³）、覆蓋面積（m²）、僅實測積分與格數；無資料時無效。 / Volume (m³), covered area (m²), measured-only integral and cell counts; invalid without usable points.
 * @endcond
 */
VolumeResult calculateGridVolume(const std::vector<Point>& measured,
    const std::vector<Point>& local,const std::vector<Point>& model) {
    /** @brief 單格的量測／累積統計暫存。 / Per-cell measurements or accumulated statistics. */
    struct Cell {double sum=0,measuredSum=0;size_t count=0,measuredCount=0;};
    std::map<std::pair<int64_t,int64_t>,Cell> cells;
    VolumeResult result;
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 以凍結輸入累積支點或格網統計，略過受保護格。 / Accumulate anchors or grid statistics from frozen inputs, skipping protected cells.
     * @param[in] points 要累積的完整點集合（m）。 / Full point set to accumulate (m).
     * @param[in] real true 使用實測資料，false 使用補償資料。 / True for observations, false for estimates.
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @par 輸出與副作用 / Output and effects
     * 無回傳值；依上述功能更新捕獲的容器、狀態或繪圖輸出。 / No return value; updates captured containers, state or rendering as described above.
     * @endcond
     */
    auto add=[&](const std::vector<Point>& points,bool real){
        for(const auto& p:points){
            if(!std::isfinite(p.x)||!std::isfinite(p.y)||!std::isfinite(p.z)||std::abs(double(p.x))>1e12||std::abs(double(p.y))>1e12){++result.invalidPoints;continue;}
            const auto x=static_cast<int64_t>(std::floor(double(p.x)/VolumeResult::cellSize));
            const auto y=static_cast<int64_t>(std::floor(double(p.y)/VolumeResult::cellSize));
            double height=std::max(0.,double(p.z));if(p.z<0)++result.belowGroundPoints;
            auto& cell=cells[{x,y}];cell.sum+=height;++cell.count;
            if(real){cell.measuredSum+=height;++cell.measuredCount;++result.measuredPoints;}
            else ++result.estimatedPoints;
        }
    };
    add(measured,true);add(local,false);add(model,false);
    if(cells.empty()){result.error="沒有可用的料堆點，無法計算體積";return result;}
    constexpr double area=VolumeResult::cellSize*VolumeResult::cellSize;
    for(const auto& entry:cells){const auto& c=entry.second;
        result.volume+=c.sum/double(c.count)*area;
        if(c.measuredCount){++result.measuredCells;result.measuredVolume+=c.measuredSum/double(c.measuredCount)*area;if(c.count>c.measuredCount)++result.mixedCells;}
        else ++result.estimateOnlyCells;
    }
    result.occupiedCells=cells.size();result.coveredArea=result.occupiedCells*area;
    result.meanHeight=result.volume/result.coveredArea;result.valid=true;return result;
}
