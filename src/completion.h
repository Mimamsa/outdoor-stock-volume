/**
 * @file completion.h
 * @brief 形狀先驗、缺測料面求解、平直化與補洞串接。 / Shape priors, missing-surface solving, flattening and gap-fill orchestration.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#pragma once
#include "cloud.h"
#include "repose.h"
#include <array>
#include <vector>

/** @brief 缺測頂部形狀：自動、無截頂或實測高度截頂。 / Missing-top hypotheses: automatic, uncapped or observation-capped. */
enum class CompletionTopMode { Automatic, Pointed, Flat };
/** @brief 取得補償頂部模式的顯示名稱。 / Get the display name of a completion top mode.
 * @param[in] mode 頂部模式。 / Top mode.
 * @return 中文模式名稱；無效值回傳未知模式。 / Chinese mode name, or unknown for an invalid value.
 */
QString completionTopModeName(CompletionTopMode mode);

/** @brief 高度場補償設定，長度公尺；推估不等同量測。 / Height-field completion in meters; estimates are not measurements. */
struct CompletionOptions {
    CompletionTopMode topMode=CompletionTopMode::Automatic; ///< 預設保留目前的自動候選比較。 / Preserve automatic candidate comparison by default.
    bool enabled=true,validate=false,smallGaps=true,largeGaps=true,wallSeams=true,objectOcclusions=true;
    double spacing=.25,maxExtrapolation=20;
    double surfaceTension=.5; // 0 preserves the previous prior-residual surface.
    double sectionStraightening=.5; // 0 keeps the previous tension-only surface; 0..1.
    bool repose=true;
    double reposeAngle=0; // Degrees; 0 estimates from measured free flanks.
    size_t maxCells=250000;
};
/** @brief 分開保存局部與模型補點、敏感度範圍及各階段狀態。 / Separate local/model estimates, sensitivity ranges and stage status. */
struct CompletionResult {
    bool valid=false;
    QString error,modelName,smallGapError,largeGapError,wallSeamError,objectOcclusionError;
    // Areas describe the coarse model domain; fine densification is not counted twice.
    double flatTopHeight=0; ///< 實測高位截頂高度（m），0 表示未選用。 / Supported flat-top height (m), zero if unused.
    double fitMedianError=0,peakLow=0,peakHigh=0,area=0,localArea=0,modelArea=0;
    double appliedTension=0;
    ReposeEstimate measuredRepose;
    bool reposeApplied=false;
    double reposeAngle=0,reposeExcessBefore=0,reposeExcessAfter=0;
    size_t reposeSlopeCells=0,reposeTopCells=0;
    QString reposeNote;
    /** @brief 粗格網配置數與有效域格數。 / Allocated coarse cells and active-domain cells. */
    size_t allocatedCells=0,activeCells=0;
    /** @brief 大範圍細補償實際執行的分塊數。 / Executed fine-completion tile count. */
    size_t fineTiles=0;
    /** @brief 稀疏量測約束格、局部補密數及需保留的原始量測。 / Sparse constrained cells, densification count and original measurements to retain. */
    size_t sparseConstraintCells=0,sparseFillPoints=0;
    /** @brief 物件遮擋背景補點、其中 Z=0 地面點及未通過格數。 / Object-occlusion estimates, zero-height ground subset and rejected cells. */
    size_t objectOcclusionPoints=0,objectGroundPoints=0,objectOcclusionRejected=0;
    size_t finalHolePatches=0,finalHolePoints=0; ///< 最終封閉孔洞及調和補點數。 / Final enclosed holes and harmonic fill points.
    std::vector<Point> sparseMeasurements;
    std::vector<Point> recoveredIslandMeasurements; ///< 最終補洞前恢復的小片量測。 / Small measured fragments restored before final filling.
    size_t anchors=0,unknownCells=0,enclosedModelCells=0; // Enclosed model-disagreement cells restored for estimation.
    size_t smallGapLocalPoints=0,smallGapModelPoints=0;
    size_t largeGapPoints=0,largeGapPatches=0,wallSeamPoints=0;
    double largeGapArea=0;
    Point low{},high{};
    std::vector<Point> local,model;
    std::vector<std::array<float,2>> modelHeightRange;
    std::vector<std::array<float,4>> boundary;
};
/** @brief 連續遮擋驗證的樣本數與高度誤差（m）。 / Contiguous holdout sample counts and height errors (m). */
struct CompletionValidation {
    size_t targets=0,reconstructed=0;
    double rmse=0,mae=0;
    QString error;
};
/** @brief 由完整去牆、歸零量測與單料堆 ROI 擬合形狀先驗，在缺失或未呈現的 XY 格新增推估表面點。
 * Fit mound priors to ROI surface anchors, then complete unmeasured XY cells using a screened residual curvature solve.
 * Inputs remain unchanged. Ground observations and finite wall barriers bound the domain.
 * Shape alternatives describe sensitivity, not calibrated statistical confidence. Unsupported inputs return an invalid result.
 * @param[in] points 完整來源點雲（m），保留供幾何限制，不受預覽抽樣影響。 / Full source cloud (m), retained for geometric constraints and independent of preview sampling.
 * @param[in] roi 地面歸零座標中的有效料堆 ROI。 / Valid pile ROI in the ground-normalized frame.
 * @param[in] walls 有限牆面報告；指標為 nullptr 時不使用牆限制。 / Finite-wall report; a null pointer disables wall constraints.
 * @param[in] options 此階段設定；長度為公尺，角度另註。 / Stage options; lengths in meters unless otherwise specified.
 * @return 局部／模型補點、敏感度範圍與報告；失敗時 valid=false，實測點不變。 / Local/model estimates, sensitivity ranges and reports; invalid on failure, observations unchanged.
 */
CompletionResult completePile(const std::vector<Point>& points,const RoiResult& roi,const WallReport* walls=nullptr,const CompletionOptions& options={});
/** @brief 遮擋一片連續側坡量測後重建並與其上緣高度比較；地面與 ROI 固定。
 * Withhold a contiguous surface patch, refit, and compare against its upper surface; ground/ROI remain fixed.
 * This tests supported reconstruction, never unseen summit/backside accuracy.
 * @param[in] points 完整來源點雲（m），保留供幾何限制，不受預覽抽樣影響。 / Full source cloud (m), retained for geometric constraints and independent of preview sampling.
 * @param[in] roi 地面歸零座標中的有效料堆 ROI。 / Valid pile ROI in the ground-normalized frame.
 * @param[in] walls 有限牆面報告；指標為 nullptr 時不使用牆限制。 / Finite-wall report; a null pointer disables wall constraints.
 * @param[in] options 此階段設定；長度為公尺，角度另註。 / Stage options; lengths in meters unless otherwise specified.
 * @return 目標／重建格數與 MAE、RMSE（m），或 error；不代表不可見面的真實精度。 / Target/reconstructed counts and MAE/RMSE (m), or error; not unseen-surface accuracy.
 */
CompletionValidation validatePileCompletion(const std::vector<Point>& points,const RoiResult& roi,const WallReport* walls=nullptr,const CompletionOptions& options={});
