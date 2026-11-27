/**
 * @file small_gaps.h
 * @brief 使用凍結支點補局部小孔。 / Local small-gap filling with frozen anchors.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#pragma once
#include "completion.h"
#include <functional>
/** @brief 以凍結支點的 0.1 m 局部曲面補細孔；不覆寫保留的量測 XY 格；ROI 漏點需獨立曲面相容才補。
 * Existing rendered measurements and estimates stay fixed; omitted observations only validate independently fitted model points.
 * New points never seed further growth.
 * blocked is a hard footprint barrier; accept also checks final height and whether support is model-dominated.
 * @param[in] points 完整來源點雲（m），保留供幾何限制，不受預覽抽樣影響。 / Full source cloud (m), retained for geometric constraints and independent of preview sampling.
 * @param[in] roi 地面歸零座標中的有效料堆 ROI。 / Valid pile ROI in the ground-normalized frame.
 * @param[in,out] result 附加有效補點、同步範圍及計數；階段錯誤寫入對應 error 欄位。 / Append accepted estimates and update ranges/counts; stage errors use the corresponding error field.
 * @param[in] blocked XY 硬屏障回呼（m）；true 表示禁止補點。 / XY hard-barrier callback (m); true forbids filling.
 * @param[in] accept 候選點接受回呼；true 才保留；若有 bool 參數則表示模型主導。 / Candidate acceptance callback; true retains it; an optional bool marks model-dominated support.
 * @par 輸出與副作用 / Output and effects
 * 無回傳值；輸出為上述原地資料更新或物件／繪圖狀態變更。 / No return value; output is the in-place data or object/rendering state update described above.
 */
void completeSmallGaps(const std::vector<Point>& points,const RoiResult& roi,CompletionResult& result,
    const std::function<bool(double,double)>& blocked,
    const std::function<bool(const Point&,bool)>& accept);
