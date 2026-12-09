/** @file object_completion.h
 * @brief 從物件外部支撐恢復被機械遮住的背景曲面。 / Restore machine-occluded background surfaces from exterior support.
 */
#pragma once
#include "completion.h"

/** @brief 保持車輛量測排除，以獨立周圍量測推估遮擋下的料面／地面。
 * Keep vehicle observations excluded while estimating occluded material or ground from independent surroundings.
 * @param[in] points 完整來源點雲，XYZ／強度不變。 / Full observations; XYZ/intensity unchanged.
 * @param[in] roi 含已確認幾何候選及排除足跡的 ROI。 / ROI with verified geometric candidates and exclusion footprints.
 * @param[in] walls 有限牆片限制，可為空。 / Optional finite-wall constraints.
 * @param[in,out] result 附加有支撐的模型背景點、敏感度及統計。 / Receives supported background estimates, sensitivity and statistics.
 * @par 輸出 / Output
 * 無回傳值；不以機械點或本次新增點作支點，無支撐位置保持未知。
 * No return value; machinery and newly added estimates never seed this pass; unsupported locations stay unknown.
 */
void completeObjectOcclusions(const std::vector<Point>& points,const RoiResult& roi,const WallReport* walls,CompletionResult& result);
