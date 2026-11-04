/**
 * @file wall_seams.h
 * @brief 遵守牆面阻隔的實測與模型料面接縫補償。 / Wall-aware bridging of measured/model surface seams.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#pragma once
#include "completion.h"
#include <functional>
// Bridge narrow measured/model seams with frozen anchors on the pile side of walls.
/**
 * @brief 以料堆側凍結支點銜接靠牆實測與模型接縫。 / Bridge measured/model seams near walls using frozen pile-side anchors.
 * @param[in] points 完整來源點雲（m），保留供幾何限制，不受預覽抽樣影響。 / Full source cloud (m), retained for geometric constraints and independent of preview sampling.
 * @param[in] roi 地面歸零座標中的有效料堆 ROI。 / Valid pile ROI in the ground-normalized frame.
 * @param[in] walls 有限牆面報告，含實測與推估牆片。 / Finite-wall report including observed and inferred strips.
 * @param[in,out] result 附加有效補點、同步範圍及計數；階段錯誤寫入對應 error 欄位。 / Append accepted estimates and update ranges/counts; stage errors use the corresponding error field.
 * @param[in] blocked XY 硬屏障回呼（m）；true 表示禁止補點。 / XY hard-barrier callback (m); true forbids filling.
 * @par 輸出與副作用 / Output and effects
 * 無回傳值；輸出為上述原地資料更新或物件／繪圖狀態變更。 / No return value; output is the in-place data or object/rendering state update described above.
 */
void completeWallSeams(const std::vector<Point>& points,const RoiResult& roi,const WallReport& walls,
    CompletionResult& result,const std::function<bool(double,double)>& blocked);
