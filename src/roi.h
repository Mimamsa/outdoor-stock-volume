/**
 * @file roi.h
 * @brief 單料堆 ROI 與有實測支撐的小料堆邊界恢復。 / Single-pile ROI and supported small-pile margin recovery.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#pragma once
#include "cloud.h"
#include <array>
#include <vector>
#include <set>
#include <map>
#include <cstdint>

/** @brief 單一料堆 XY 格網 ROI，單位公尺；孔洞納入範圍不會產生新點。
 * Single-pile XY raster ROI in meters; including an enclosed hole never synthesizes measurements.
 */
struct RoiOptions {
    bool enabled=true,excludeObjects=true,adaptiveCore=true,separateNeighbors=true;
    /** @brief 最終 ROI 恢復一般料堆實測側坡；牆線輔助核心關閉此選項。 / Recover measured full-size flanks in final ROI; disabled for preliminary wall evidence. */
    bool recoverMeasuredBoundary=true;
    double cellSize=.5,minHeight=.4,keepHeight=.15;
    size_t minPointsPerCell=3;
    double bridgeDistance=1.,coreRadius=3.,margin=1.,minArea=10.;
    double minRecoveryArea=.75; // Measured continuous lobe support, m²; at least three cells.
};
/** @brief XY 遮罩、細緻坡腳成員與邊界統計；不產生量測點。 / XY mask, fine-toe membership and boundary statistics; never synthesizes observations. */
struct RoiResult {
    bool valid=false;
    QString error;
    double cellSize=.5,x0=0,y0=0,area=0,missingArea=0;
    size_t width=0,height=0,pointCount=0,seedCells=0,eligibleSeedCells=0;
    double requestedCoreRadius=0,usedCoreRadius=0;
    bool coreAdapted=false;
    /** @brief 有實測低谷證據的鄰堆流域，補償亦不得進入。 / Neighbor basins supported by observed valleys, also forbidden to completion. */
    std::vector<unsigned char> neighborExclusion;
    size_t neighborExcludedCells=0,neighborRemovedCells=0;
    double neighborHeightThreshold=0;
    /** @brief 判斷位置是否位於已排除鄰堆。 / Test an excluded neighboring basin.
     * @param[in] x X 座標（m）。 / X coordinate (m).
     * @param[in] y Y 座標（m）。 / Y coordinate (m).
     * @return true 表示該格禁止納入料堆及補償。 / True forbids inclusion and completion in the cell.
     */
    bool excludesNeighbor(double x,double y) const;
    std::vector<unsigned char> mask; // 1 footprint, 2 empty, 3 wall-contact, 4 fine fringe, 5 measured surface band.
    /** @brief 雜點混合格的局部斜面：中心 XY、中心 Z、斜率 XY；只接受距面 ≤0.25 m 的實測。 / Local plane bands: center XY/Z and XY slopes; accept observations within 0.25 m. */
    std::map<size_t,std::array<double,5>> surfaceBands;
    static constexpr double fringeSpacing=.1;
    std::set<std::array<float,3>> fringePoints;
    std::set<std::array<int64_t,2>> fringeFootprint;
    std::set<std::array<float,3>> islandPoints; ///< 封閉模型小洞中恢復的原始量測。 / Restored observations in enclosed model holes.
    std::set<std::array<int64_t,2>> islandFootprint; ///< 恢復量測的 0.1 m 占地。 / Restored 0.1 m footprints.
    std::shared_ptr<const WallReport> contactWalls;
    std::shared_ptr<ObjectReport> objects;
    double supportX=0,supportY=0;
    size_t contactCells=0;
    size_t lowCells=0; // 已恢復的實測側坡與低位邊界格。 / Recovered measured flank and toe cells.
    std::vector<std::array<float,4>> boundary; // x1,y1,x2,y2 at Z=0.
    Point low{},high{};
    /** @brief 判斷 XY 是否落入 ROI，不依賴顯示點數。 / Test XY membership independent of preview sampling.
     * @param[in] x 查詢 X 座標（m）。 / Query X coordinate (m).
     * @param[in] y 查詢 Y 座標（m）。 / Query Y coordinate (m).
     * @return true 表示通過對應 XY 或實測點成員檢查；無效或域外為 false。 / True for accepted XY or observed-point membership; false if invalid or outside.
     */
    bool contains(double x,double y) const;
    /** @brief 實測點使用實際高度檢查靠牆區。 / Height-aware measured-point membership.
     * @param[in] point 查詢點，XYZ 單位公尺。 / Query point, XYZ in meters.
     * @return true 表示通過對應 XY 或實測點成員檢查；無效或域外為 false。 / True for accepted XY or observed-point membership; false if invalid or outside.
     */
    bool contains(const Point& point) const;
};
/** @brief 對已地面歸零點雲，以離地支撐、閉運算、主連通區與封閉孔洞取得單一料堆 ROI。
 * Extract a single-pile ROI from ground-normalized points using elevated support, closing,
 * largest supported component, and enclosed-hole inclusion. No semantic guarantee or hole interpolation.
 * Invalid/oversized/unsupported inputs return an invalid ROI; callers retain the unfiltered cloud.
 * @param[in] points 完整來源點雲（m），保留供幾何限制，不受預覽抽樣影響。 / Full source cloud (m), retained for geometric constraints and independent of preview sampling.
 * @param[in] options 此階段設定；長度為公尺，角度另註。 / Stage options; lengths in meters unless otherwise specified.
 * @param[in] walls 有限牆面報告；指標為 nullptr 時不使用牆限制。 / Finite-wall report; a null pointer disables wall constraints.
 * @return ROI 遮罩、邊界與統計；不適用時 valid=false 並附 error。 / ROI mask, boundary and statistics; invalid with error when unsupported.
 */
RoiResult extractPileRoi(const std::vector<Point>& points,const RoiOptions& options={},const WallReport* walls=nullptr);

/** @brief 重建格網統計與量測包圍範圍，不修改來源點。
 * @param[in] points 完整來源點雲（m），保留供幾何限制，不受預覽抽樣影響。 / Full source cloud (m), retained for geometric constraints and independent of preview sampling.
 * @param[in,out] roi 既有 ROI，更新統計與邊界。 / Existing ROI whose statistics and boundary are refreshed.
 * @param[in] keepHeight 納入料堆的最低離地高度（m）。 / Minimum retained pile height above ground (m).
 * @par 輸出與副作用 / Output and effects
 * 無回傳值；輸出為上述原地資料更新或物件／繪圖狀態變更。 / No return value; output is the in-place data or object/rendering state update described above.
 */
void refreshRoiStatistics(const std::vector<Point>& points,RoiResult& roi,double keepHeight);

struct CompletionResult;
/** @brief 恢復補償面封閉小洞中的連續微小實測料面，不改寫量測或模型。
 * Restore coherent measured fragments inside enclosed completion holes, preserving observations and estimates.
 * @param[in] points 完整去牆來源量測（m）。 / Full dewalled observations (m).
 * @param[in,out] roi 已排除物件與鄰堆的 ROI，加入逐點成員及更新統計。 / ROI with object/neighbor exclusions; receives point memberships and statistics.
 * @param[in] completion 有效補償結果，提供封閉域及周圍高度。 / Valid completion supplying the enclosed domain and surrounding heights.
 * @param[in] walls 有限實測及推估牆；可為 nullptr。 / Finite measured/inferred walls; may be null.
 * @param[in] keepHeight 保留量測最低高度（m）。 / Minimum retained observation height (m).
 * @return 新恢復的原始點數；無合格小洞時為 0。 / Newly restored observation count, zero if unsupported.
 */
size_t recoverMeasuredSurfaceIslands(const std::vector<Point>& points,RoiResult& roi,const CompletionResult& completion,const WallReport* walls,double keepHeight);
