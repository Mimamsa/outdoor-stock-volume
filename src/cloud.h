/**
 * @file cloud.h
 * @brief 點雲資料結構、PLY 讀取及完整流程串接。 / Cloud data, PLY loading and pipeline orchestration.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#pragma once
#include <QString>
#include <vector>
#include <limits>
#include <memory>
struct VolumeResult;
struct MeshVolumeResult;
struct CompletionOptions;
struct CompletionResult;
struct CompletionValidation;
struct WallReport;
struct WallOptions;
struct RoiResult;
struct ObjectReport;
struct RoiOptions;
/** @brief 公尺制 XYZ 與可選強度。 / XYZ in meters with optional intensity. */
struct Point { float x,y,z; float intensity=std::numeric_limits<float>::quiet_NaN(); };
/** @brief 原座標地面 Z=aX+bY+c；公尺，RMSE 為法向距離。 / Source ground plane and orthogonal RMSE in meters. */
struct GroundPlane {
    bool valid=false;
    /** @brief 弱低位擬合被具多數支撐的主要量測層取代。 / A majority-supported dominant layer replaced a weak low fit. */
    bool dominantLayer=false;
    /** @brief 弱支撐平面以同一代表點集合的較強支撐候選取代，維持下方點限制。 / A better-supported candidate replaces a weak fit on the same bank, retaining below-plane limits. */
    bool supportRefined=false;
    double a=0,b=0,c=0,rmse=0,supportRatio=0,belowRatio=0;
    size_t candidates=0,inliers=0;
    QString error;
};
/** @brief 由每個 1 m XY 格的低位代表點做受坡度限制的穩健平面估計。
 * Robust plane estimation on spatially balanced low representatives, assuming approximately Z-up input.
 * 弱支撐可重比同組代表；主要量測層需獨立較強證據。 / Weak support can recheck the same bank; dominant-layer substitution requires independent stronger evidence.
 * Returns invalid when support is insufficient; does not infer ground hidden by a pile.
 * @param[in] points 完整來源點雲（m），保留供幾何限制，不受預覽抽樣影響。 / Full source cloud (m), retained for geometric constraints and independent of preview sampling.
 * @return 地面係數與支撐誤差；無足夠支撐時 valid=false 並附 error。 / Plane and support statistics; invalid with error when unsupported.
 */
GroundPlane estimateGround(const std::vector<Point>& points);
/** @brief 剛體旋轉地面法向至 +Z，將 (0,0,c) 移至原點，距離單位公尺。
 * Rigidly rotate the plane normal to +Z and translate (0,0,c) to zero, preserving distances.
 * @param[in,out] points 原座標點雲，原地更新 XYZ（m）。 / Source points; XYZ updated in place (m).
 * @param[in] ground 有效的原座標地面估計；無效時不處理。 / Source-frame ground estimate; invalid input is ignored.
 * @par 輸出與副作用 / Output and effects
 * 無回傳值；輸出為上述原地資料更新或物件／繪圖狀態變更。 / No return value; output is the in-place data or object/rendering state update described above.
 */
void normalizeGround(std::vector<Point>& points,const GroundPlane& ground);
/** @brief 體素去雜點的執行狀態、移除計數及說明。 / Voxel-denoising status, removal counts and explanation. */
struct ComponentDenoiseReport {
    bool attempted=false,applied=false;
    size_t components=0,removedComponents=0,removedCount=0;
    size_t surfaceRemovedCount=0;
    QString message;
};
/** @brief 完整處理結果、階段報告及顯示抽樣；計算與匯出使用完整資料。 / Full processing results, stage reports and display samples; calculations and export use full data. */
struct Cloud {
    GroundPlane ground;
    ComponentDenoiseReport componentDenoise;
    std::shared_ptr<VolumeResult> volume;
    std::shared_ptr<MeshVolumeResult> meshVolume;
    std::shared_ptr<RoiResult> roi;
    std::shared_ptr<WallReport> walls;
    std::shared_ptr<CompletionResult> completion;
    std::shared_ptr<CompletionValidation> completionValidation;
    std::vector<Point> localFill,modelFill;
    size_t wallFilteredCount=0,voxelFilteredCount=0;
    std::vector<Point> before,after;
    std::vector<Point> processed; // Full final measurements, before preview sampling.
    size_t originalCount=0,denoisedCount=0,noiseRemoved=0,reducedCount=0;
    Point low{},high{};
    float zMin=0,zMax=0,intensityMin=0,intensityMax=0;
    bool hasIntensity=false;
    QString error;
};
/** @brief 半徑鄰域去雜點設定；距離公尺，不計查詢點本身。 / Radius filter in meters, excluding self. */
struct DenoiseOptions {
    bool enabled=true; double radius=0.2; size_t minNeighbors=4;
    bool componentFilter=true;
    bool denseComponentsOnly=true; // Pipeline: auto-enable at >=5 raw points per voxel.
    bool surfaceFilter=true; // Reject sparse elevated residuals above a robust local height field.
    double componentRadius=.2;
    size_t minComponentVoxels=50;
    double maxComponentExtent=2.;
};
/** @brief 體素化後移除小群與缺乏局部表面支撐的高處雜點。 / After voxelization, remove small detached 3-D components and, when
 * surfaceFilter is enabled, positive outliers above a robust local height field.
 * Surface filtering requires ground-normalized data; processCloud enforces this.
 * Both checks require a larger supported component. Never select only the largest component.
 * Preserves surviving coordinates/intensity and input order; distances in meters.
 * @param[in,out] points 體素化點雲；表面檢查需要地面歸零，保留點不移動。 / Voxelized points; surface checks require ground alignment, survivors stay fixed.
 * @param[in] options 此階段設定；長度為公尺，角度另註。 / Stage options; lengths in meters unless otherwise specified.
 * @return 實際執行狀態、刪除數及略過原因。 / Execution status, removal counts and skip reason.
 */
ComponentDenoiseReport removeSmallDisconnectedComponents(std::vector<Point>& points,const DenoiseOptions& options={});
/** @brief 原地移除半徑內鄰居不足的點，不移動保留點；所有判斷使用同一份輸入。
 * Remove points with too few radius neighbors in place, preserving surviving coordinates.
 * Decisions use the unchanged input, retaining separate real piles rather than only the largest component.
 * @return 移除點數。 / Removed point count.
 * @throws std::runtime_error 無效參數或非有限／過大座標。 / Invalid options or unsupported coordinates.
 * @param[in,out] points 待過濾點雲；保留點的座標、強度與順序不變。 / Filtered in place; surviving coordinates, intensity and order are preserved.
 * @param[in] options 此階段設定；長度為公尺，角度另註。 / Stage options; lengths in meters unless otherwise specified.
 */
size_t removeRadiusOutliers(std::vector<Point>& points,const DenoiseOptions& options={});
/** @brief 固定 0.1 m、原點對齊的三維體素質心；忽略非有限 XYZ，平均有限強度。
 * Fixed origin-aligned 0.1 m voxel centroids; skips nonfinite XYZ, averages finite intensity.
 * @throws std::runtime_error 座標超出索引範圍。 / Coordinates outside supported indexing range.
 * @param[in] points 完整來源點雲（m），保留供幾何限制，不受預覽抽樣影響。 / Full source cloud (m), retained for geometric constraints and independent of preview sampling.
 * @return 每體素一點；僅平均有限強度，缺失強度維持 NaN。 / One centroid per voxel; average finite intensities, otherwise NaN.
 */
std::vector<Point> voxelDownsample(const std::vector<Point>& points);
/** @brief 讀取 ASCII/雙端序 binary PLY，先去雜點再降取樣、地面歸零、牆面去除與 ROI；顯示上限不影響處理。
 * Load ASCII/either-endian binary PLY, radius-filter, downsample, align ground, remove supported walls, and extract ROI. Preview limits never affect processing.
 * @param displayLimit 每側顯示上限，0 為全部。 / Per-pane cap; zero means all.
 * @param roiOptions nullptr 使用預設單料堆 ROI；enabled=false 停用。 / Null uses default single-pile ROI; disabled skips it.
 * @param wallOptions nullptr 使用預設牆面偵測；enabled=false 停用。 / Null uses default wall detection; disabled skips it.
 * @param completionOptions nullptr 使用預設表面補償；enabled=false 停用。 / Null uses default surface completion; disabled skips it.
 * @note ROI 需有效地平面；失敗時保留完整點雲並回報 roi->error。 / Invalid ground/ROI leaves the full cloud available with a reason.
 * @param[in] path 來源 PLY 路徑，支援 ASCII 及雙端序 binary。 / Source ASCII or either-endian binary PLY path.
 * @param[in] denoise 原始及體素後去雜點設定。 / Raw and post-voxel denoising options.
 * @param[in] alignGround 是否估計地面並執行剛體歸零。 / Whether to estimate and rigidly normalize ground.
 * @return 完整處理點、預覽、各步驟報告；例外轉存 error，來源檔不變。 / Full processed points, previews and stage reports; exceptions become error, source file is unchanged.
 */
Cloud processCloud(const QString& path,size_t displayLimit=1000000,const DenoiseOptions& denoise={},bool alignGround=true,const RoiOptions* roiOptions=nullptr,const WallOptions* wallOptions=nullptr,const CompletionOptions* completionOptions=nullptr);
