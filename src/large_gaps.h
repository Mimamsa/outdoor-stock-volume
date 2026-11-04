/**
 * @file large_gaps.h
 * @brief 補有邊界支撐的封閉大孔。 / Filling supported enclosed large gaps.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#pragma once
#include "completion.h"
#include <functional>
// Fill enclosed gaps in rendered coverage, including compatible ROI omissions.
// Rendered measurements remain fixed; hidden measurements veto disagreement.
/**
 * @brief 補有邊界支撐的封閉大孔，遵守隱藏量測及屏障。 / Fill supported enclosed large gaps while respecting hidden measurements and barriers.
 * @param[in] points 完整來源點雲（m），保留供幾何限制，不受預覽抽樣影響。 / Full source cloud (m), retained for geometric constraints and independent of preview sampling.
 * @param[in] roi 地面歸零座標中的有效料堆 ROI。 / Valid pile ROI in the ground-normalized frame.
 * @param[in,out] result 附加有效補點、同步範圍及計數；階段錯誤寫入對應 error 欄位。 / Append accepted estimates and update ranges/counts; stage errors use the corresponding error field.
 * @param[in] maxDistance 距離實測支撐的允許上限（m）。 / Maximum allowed distance from observed support (m).
 * @param[in] blocked XY 硬屏障回呼（m）；true 表示禁止補點。 / XY hard-barrier callback (m); true forbids filling.
 * @param[in] prior XY→基準、下界、上界高度（m）回呼；敏感度非信賴區間。 / XY to baseline/lower/upper height (m) callback; sensitivity is not a confidence interval.
 * @param[in] accept 候選點接受回呼；true 才保留；若有 bool 參數則表示模型主導。 / Candidate acceptance callback; true retains it; an optional bool marks model-dominated support.
 * @par 輸出與副作用 / Output and effects
 * 無回傳值；輸出為上述原地資料更新或物件／繪圖狀態變更。 / No return value; output is the in-place data or object/rendering state update described above.
 */
void completeLargeGaps(const std::vector<Point>& points,const RoiResult& roi,CompletionResult& result,
    double maxDistance,const std::function<bool(double,double)>& blocked,
    const std::function<std::array<double,3>(double,double)>& prior,
    const std::function<bool(const Point&)>& accept);
