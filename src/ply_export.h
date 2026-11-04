/**
 * @file ply_export.h
 * @brief 完整處理點雲 XYZ／強度的原子 PLY 匯出。 / Atomic PLY export of full processed XYZ/intensity data.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#pragma once
#include "cloud.h"

// Atomic binary little-endian PLY export of full measurements and completion.
// Unknown intensity (including synthetic points) remains NaN, never fabricated.
// Throws std::runtime_error on invalid/empty input or write failure.
/**
 * @brief 以原子寫入匯出完整處理點及補點，保留 XYZ 與強度。 / Atomically export full processed and completed XYZ/intensity points.
 * @param[in] path 輸出 PLY 路徑，採 binary little-endian float32。 / Destination binary little-endian float32 PLY path.
 * @param[in] cloud 完整處理資料；有效補償一併輸出，未知強度維持 NaN。 / Full processed data including valid completion; unknown intensity remains NaN.
 * @return 寫出的總點數；失敗拋出 std::runtime_error，來源點雲不變。 / Total written point count; throws std::runtime_error on failure, input cloud unchanged.
 */
size_t exportProcessedPly(const QString& path,const Cloud& cloud);
