/**
 * @file walls.h
 * @brief 有限牆面偵測、查詢與接觸精修。 / Finite-wall detection, queries and contact refinement.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#pragma once
#include "cloud.h"
#include <array>
#include <map>
#include <vector>

/** @brief 地面歸零後的保守牆面偵測設定，長度皆為公尺。
 * Conservative wall detection in ground-normalized coordinates; all lengths in meters.
 */
struct WallOptions {
    bool enabled=true,connectGaps=true;
    double maxGap=80.;
    double distance=.12,minHeight=1.5,minLength=6.;
};
/** @brief 有限牆片，inferred 區分實測支撐與端點補接；正規化平面 nx*x+ny*y+nz*z+d=0。
 * Finite wall strip on a normalized plane, with explicit inferred provenance; tangent is (-ny,nx)/hypot(nx,ny).
 */
struct WallStrip {
    std::array<double,4> plane{};
    double t0=0,t1=0,z0=0,z1=0;
    bool inferred=false;
};
/** @brief 一段實測牆的端點與量測高度範圍，單位公尺。 / Observed wall-run endpoints and measured height range, in meters. */
struct WallRun {std::array<double,4> line{};double z0=0,z1=0;};
/** @brief 實測／推估有限牆片、查詢索引、輪廓及刪除統計。 / Observed/inferred finite strips, query index, outlines and removal statistics. */
struct WallReport {
    bool attempted=false;
    double tolerance=.12;
    QString error;
    size_t seedPatches=0,wallCount=0,removedCount=0,contactFragments=0;
    std::vector<WallStrip> strips;
    std::vector<WallRun> runs;
    size_t residualRemovedCount=0,capFragments=0; ///< 補接後殘牆移除點及薄牆頂片數。 / Post-link residual removals and thin cap patches.
    size_t inferredCount=0;
    double inferredLength=0;
    std::map<std::pair<long long,long long>,std::vector<size_t>> spatialIndex;
    std::vector<std::array<float,6>> outlines,inferredOutlines;
    /** @brief 只判斷實測支撐牆片附近點，跳過推估片。 / Test observed finite strips only, skipping inferred geometry.
     * @param[in] p 輸入幾何點（m）。 / Input geometric point (m).
     * @param[in] tolerance 牆距容許值（m）；負值使用報告預設值。 / Wall-distance tolerance (m); negative selects report default.
     * @return true 表示命中牆面或被牆阻擋。 / True for wall membership or obstruction.
     */
    bool isWallPoint(const Point& p,double tolerance=-1) const;
    /** @brief 牆面投影與 XY 方格的保守相交測試，供 ROI 格網屏障。
     * Conservative XY footprint overlap, used as a raster barrier for ROI morphology.
     * @param[in] x 查詢 X 座標（m）。 / Query X coordinate (m).
     * @param[in] y 查詢 Y 座標（m）。 / Query Y coordinate (m).
     * @param[in] cellSize 查詢 XY 方格邊長（m）。 / Query XY square side length (m).
     * @return true 表示此位置受阻擋。 / True if this location is blocked.
     */
    bool blocksXY(double x,double y,double cellSize) const;
    /** @brief 有限牆線是否隔開兩個 XY 位置（各牆片中間高度）。 / Finite wall crossing at each strip midheight.
     * @param[in] fromX 支撐端 X 座標（m）。 / Support endpoint X (m).
     * @param[in] fromY 支撐端 Y 座標（m）。 / Support endpoint Y (m).
     * @param[in] toX 目標 X 座標（m）。 / Target X coordinate (m).
     * @param[in] toY 目標 Y 座標（m）。 / Target Y coordinate (m).
     * @return true 表示命中牆面或被牆阻擋。 / True for wall membership or obstruction.
     */
    bool crossesXY(double fromX,double fromY,double toX,double toY) const;
    /** @brief 在候選表面實際高度檢查有限牆平面，避免整段高度投影過度排除。
     * @param[in] fromX 支撐端 X 座標（m）。 / Support endpoint X (m).
     * @param[in] fromY 支撐端 Y 座標（m）。 / Support endpoint Y (m).
     * @param[in] point 查詢點，XYZ 單位公尺。 / Query point, XYZ in meters.
     * @param[in] clearance 候選表面距牆安全間距（m）。 / Candidate surface clearance from walls (m).
     * @return true 表示命中牆面或被牆阻擋。 / True for wall membership or obstruction.
     */
    bool blocksSurface(double fromX,double fromY,const Point& point,double clearance=.02) const;
};
/** @brief 先找高且近垂直的平面局部片，再合併共平面、具長度支撐的牆片；原地去除牆面附近點。
 * Detect tall, near-vertical planar patches, aggregate supported coplanar strips, then remove nearby points in place.
 * Refines short residual vertical patches beside supported walls using local measured geometry.
 * Requires ground-normalized, finite meter coordinates. Surviving coordinates/intensity are unchanged.
 * No pile-side half-space crop; contact points inside distance tolerance remain geometrically ambiguous.
 * @param[in,out] points 地面歸零點雲，原地刪除牆點，保留點不移動。 / Ground-aligned cloud; wall points removed in place, survivors unchanged.
 * @param[in] options 此階段設定；長度為公尺，角度另註。 / Stage options; lengths in meters unless otherwise specified.
 * @return 有限牆片、索引、輪廓與刪除統計；失敗原因存 error。 / Finite strips, index, outlines and removal statistics; error explains failure.
 */
WallReport detectAndRemoveWalls(std::vector<Point>& points,const WallOptions& options={});

/** @brief 以有限直線補接牆端點，分開記錄推估，不據此刪除量測點。
 * Connect supported wall endpoints using finite inferred strips, without deleting measured points.
 * Collinear continuation is preferred. Parallel terminal ends may close a missing side only when
 * sufficient pile evidence lies predominantly on one side. No infinite wall extrapolation.
 * @param pileSupport 地面歸零後的料堆實測支撐；空陣列只允許同線延續。 / Normalized pile support; empty permits collinear continuation only.
 * @param[in,out] report 牆報告，更新推估牆片、索引、輪廓與統計，不刪量測。 / Wall report; inferred strips, index, outlines and statistics updated without deleting measurements.
 * @param[in] options 此階段設定；長度為公尺，角度另註。 / Stage options; lengths in meters unless otherwise specified.
 * @par 輸出與副作用 / Output and effects
 * 無回傳值；輸出為上述原地資料更新或物件／繪圖狀態變更。 / No return value; output is the in-place data or object/rendering state update described above.
 */
void connectWallEndpoints(WallReport& report,const WallOptions& options={},const std::vector<Point>& pileSupport={});

/** @brief 補接牆旁僅由實測垂直薄片確認的殘牆精修，不直接以推估線刪點。
 * @param[in,out] points 原地刪除由局部幾何確認的殘牆點。 / Residual wall points confirmed by local geometry are removed in place.
 * @param[in,out] report 新增實測支撐牆片並更新接觸與刪除統計。 / Add observed strips and update contact and removal statistics.
 * @par 輸出與副作用 / Output and effects
 * 無回傳值；輸出為上述原地資料更新或物件／繪圖狀態變更。 / No return value; output is the in-place data or object/rendering state update described above.
 */
void refineInferredWallContacts(std::vector<Point>& points,WallReport& report);

/** @brief 補接後以既有實牆幾何清理稀疏殘片與薄牆頂，不擴大整面刪除帶。
 * Refine sparse measured wall fragments and thin caps after linking, without widening the whole deletion band.
 * @param[in,out] points 歸零來源，原地刪除殘牆；保留點不動。 / Ground-aligned source; removes wall residuals, survivors unchanged.
 * @param[in,out] report 更新殘片與刪除統計，保留原牆端點及推估連接。 / Updates fragments/removal statistics while preserving runs and inferred links.
 * @par 輸出與副作用 / Output and effects
 * 無回傳值；量測與強度不做平滑或縮放。 / No return value; observations and intensity are not smoothed or scaled.
 */
void refineWallResiduals(std::vector<Point>& points,WallReport& report);
