/** @file completion_tiles.h
 * @brief 細補償的有界分塊執行。 / Bounded tiled execution for fine completion.
 */
#pragma once
#include "completion.h"
#include <functional>

/** @brief 細補償階段，決定提交時更新的統計。 / Fine stage selecting committed statistics. */
enum class FineCompletionStage { Small,Large,Seam };
/**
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
 */
void runFineCompletion(const std::vector<Point>& points,const RoiResult& roi,CompletionResult& result,
    double halo,FineCompletionStage stage,
    const std::function<void(const std::vector<Point>&,const RoiResult&,CompletionResult&)>& complete);
