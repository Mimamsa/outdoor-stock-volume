/** @file sparse_constraints.h
 * @brief 稀疏實測料面約束及局部補密。 / Sparse measured-surface constraints and local densification.
 */
#pragma once
#include "completion.h"
#include "roi.h"
#include <functional>

/** @brief 恢復有效重建域內幾何一致的稀疏實測，並補密其所在粗格。
 * Restore coherent sparse observations inside the supported reconstruction and densify their coarse cells.
 * @param[in] points 完整來源量測（m），不修改。 / Full observations (m), unchanged.
 * @param[in,out] roi 工作 ROI，新增逐點實測成員，供後續細補償使用。 / Working ROI receiving exact measured memberships for fine completion.
 * @param[in,out] result 凍結粗曲面後附加局部模型補點及保留量測名單。 / Frozen coarse surface receiving estimates and retained-observation identities.
 * @param[in] spacing 粗格邊長（m）。 / Coarse cell size (m).
 * @param[in] supported 檢查有效粗域、硬屏障及量測一致性。 / Active coarse domain, hard barriers and observation consistency.
 * @param[in] accept 檢查實際補點高度、有限牆與頂高。 / Actual estimate height, finite walls and top cap.
 * @par 輸出 / Output
 * 無回傳值；新增點不作本次恢復的支點，實測 XYZ／強度不變。
 * No return value; additions never seed this pass, and measured XYZ/intensity are unchanged.
 */
void constrainSparseSurface(const std::vector<Point>& points,RoiResult& roi,CompletionResult& result,double spacing,
    const std::function<bool(const Point&)>& supported,const std::function<bool(const Point&)>& accept);

/** @brief 以凍結邊界高度求解封閉輸出孔洞，不跨硬屏障或開放缺面。
 * Solve enclosed output holes from frozen boundary heights without crossing barriers or open gaps.
 * @param[in] points 完整來源，用於實測占用與空地否決。 / Full source for measured occupancy and ground vetoes.
 * @param[in] roi 有效 ROI，含通過檢查的稀疏量測。 / Valid ROI including accepted sparse observations.
 * @param[in,out] result 附加調和補面及對應統計，不修改既有點。 / Receives harmonic fill and statistics; existing points stay fixed.
 * @param[in] accept 有效域、未知區、物件及實際高度牆面檢查。 / Domain, uncertainty, object and actual-height wall checks.
 * @par 輸出 / Output
 * 無回傳值；超限或不一致孔洞保持空白。 / No return value; oversized or inconsistent holes remain unknown.
 */
void completeEnclosedSurfaceHoles(const std::vector<Point>& points,const RoiResult& roi,CompletionResult& result,
    const std::function<bool(const Point&)>& accept);
