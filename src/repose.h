/**
 * @file repose.h
 * @brief 實測自由側坡角度估計及平頂保護下的柔性側坡上限。 / Measured free-flank angles and soft slope limits with flat-top protection.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#pragma once
#include "cloud.h"
struct RoiResult;
struct WallReport;

/** @brief 空間均衡的實測自由側坡角度（度），不等同材料實驗值。 / Spatially balanced, locally planar free-flank inclinations; not a laboratory material test. */
struct ReposeEstimate {
    bool valid=false;
    double angle=0,lowerQuartile=0,upperQuartile=0;
    size_t samples=0;
    QString error;
};
/**
 * @brief 從空間均衡且近似平面的自由側坡估計角度。 / Estimate inclination from spatially balanced, locally planar free flanks.
 * @param[in] points 完整來源點雲（m），保留供幾何限制，不受預覽抽樣影響。 / Full source cloud (m), retained for geometric constraints and independent of preview sampling.
 * @param[in] roi 地面歸零座標中的有效料堆 ROI。 / Valid pile ROI in the ground-normalized frame.
 * @param[in] walls 有限牆面報告；指標為 nullptr 時不使用牆限制。 / Finite-wall report; a null pointer disables wall constraints.
 * @return 角度及四分位數（度）、樣本數；支撐不足時無效並附 error。 / Angle and quartiles (degrees), sample count; invalid with error when unsupported.
 */
ReposeEstimate estimateReposeAngle(const std::vector<Point>& points,const RoiResult& roi,const WallReport* walls=nullptr);

/** @brief 平直化後的柔性側坡限制結果；固定實測格與平頂。 / Soft free-slope bound after flattening; observed cells and flat top remain fixed. */
struct ReposeSlopeResult {
    bool valid=false;
    QString error;
    std::vector<double> heights;
    size_t constrainedCells=0,preservedTopCells=0;
    double excessBefore=0,excessAfter=0;
};
/**
 * @brief 在平直料面上施加柔性側坡上限，固定實測格與平頂。 / Apply a soft slope limit to a flattened surface while fixing observations and flat tops.
 * @param[in] flat 平直化基準高度（m），列優先、width×height。 / Flattened baseline heights (m), row-major width by height.
 * @param[in] active 與高度陣列等長的有效域遮罩。 / Active-domain mask matching the height array.
 * @param[in] adjustable 與高度陣列等長的可調整補償格遮罩。 / Adjustable estimated-cell mask matching the height array.
 * @param[in] width 格網欄數。 / Number of grid columns.
 * @param[in] height 格網列數。 / Number of grid rows.
 * @param[in] spacing 格距（m），必須為正有限值。 / Grid spacing (m), positive and finite.
 * @param[in] angle 參考側坡角 5～65°；屬柔性上限。 / Reference flank angle, 5–65 degrees; a soft bound.
 * @return 調整後高度（m）與超限 RMS（m/m）；無效時附 error。 / Adjusted heights (m) and excess RMS (m/m); error on invalid input.
 */
ReposeSlopeResult limitReposeSlopes(const std::vector<double>& flat,
    const std::vector<unsigned char>& active,const std::vector<unsigned char>& adjustable,
    size_t width,size_t height,double spacing,double angle);
