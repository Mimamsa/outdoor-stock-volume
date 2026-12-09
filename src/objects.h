/**
 * @file objects.h
 * @brief 依幾何證據排除分離的疑似剛性物件。 / Geometric exclusion of detached rigid-object candidates.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#pragma once
#include "cloud.h"
#include <array>
#include <set>
#include <utility>

/** @brief 幾何疑似剛性物件的範圍、平面證據及點數。 / Bounds, planar evidence and count for a geometric rigid-object candidate. */
struct ObjectCandidate {
    Point low{},high{};
    double length=0,width=0,verticalFraction=0,roofFraction=0;
    bool raisedArm=false; ///< 車體證據合格，另有狹窄高動臂。 / Verified body with a narrow elevated boom.
    size_t points=0;
};
/** @brief 幾何疑似剛性物件，非語意車輛辨識；不依檔名、位置或強度。 / Geometric rigid-object candidates; no filename, position or intensity special cases. */
struct ObjectReport {
    bool attempted=false;
    QString error;
    double cellSize=.25;
    size_t components=0,removedPoints=0;
    std::vector<ObjectCandidate> candidates;
    std::set<std::pair<long long,long long>> excluded;
    std::vector<std::array<float,6>> outlines;
    /**
     * @brief 查詢量測與一般補償的剛性物件排除格；獨立背景重建另行驗證。 / Query object exclusion for observations and ordinary filling; independent backgrounds require separate validation.
     * @param[in] x 查詢 X 座標（m）。 / Query X coordinate (m).
     * @param[in] y 查詢 Y 座標（m）。 / Query Y coordinate (m).
     * @return true 表示此位置受阻擋。 / True if this location is blocked.
     */
    bool blocksXY(double x,double y) const;
};
/** @brief 從未做 ROI 形態學的完整去牆量測分離緊湊剛性物件，並更新 ROI。
 * Preserves the dominant pile component. Compact detached components require both elevated
 * planar roof and vertical surface evidence; structures attached at all tested heights are retained.
 * 七層分離最高至 2.8 m；高層候選回收同占用格內低位車體再驗證。 / Seven slices up to 2.8 m recover lower-body observations in the same cells before verification.
 * 狹窄高動臂需另以低位車體證據確認，不全面放寬高度。 / Narrow elevated booms require independently verified lower bodies, not a global height relaxation.
 * Only ROI membership changes. Source points and intensity remain unchanged.
 * @param[in] points 完整來源點雲（m），保留供幾何限制，不受預覽抽樣影響。 / Full source cloud (m), retained for geometric constraints and independent of preview sampling.
 * @param[in,out] roi 更新物件排除遮罩、報告及統計；來源點不改變。 / Update object exclusion mask, report and statistics; source points stay unchanged.
 * @param[in] keepHeight 納入料堆的最低離地高度（m）。 / Minimum retained pile height above ground (m).
 * @par 輸出與副作用 / Output and effects
 * 無回傳值；輸出為上述原地資料更新或物件／繪圖狀態變更。 / No return value; output is the in-place data or object/rendering state update described above.
 */
void excludeRigidObjects(const std::vector<Point>& points,RoiResult& roi,double keepHeight=.15);
