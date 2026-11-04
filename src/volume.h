/**
 * @file volume.h
 * @brief 0.1 m XY 柵格平均高度積分與體積報告。 / Volume reports and mean-height integration on 0.1 m XY cells.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#pragma once
#include "cloud.h"

/** @brief 三角網格積分結果；體積 m³、面積 m²、邊長 m。 / Triangle-mesh integral; volume m³, area m² and edge length m. */
struct MeshVolumeResult {
    bool valid=false;
    QString error;
    double volume=0,coveredArea=0,meanHeight=0,maxEdge=.5;
    size_t vertices=0,triangles=0,rejectedTriangles=0,invalidPoints=0;
};
// XY Delaunay surface; integrate each triangle above Z=0 using its true
// projected area and mean vertex height. Long edges are omitted, not filled.
/**
 * @brief 將 XY Delaunay 三角面的投影面積乘平均頂點高度積分。 / Integrate XY Delaunay triangles using projected area and mean vertex height.
 * @param[in] measured 完整保留實測點（m）；非預覽抽樣，來源不變。 / Full retained observations (m), not preview samples; unchanged.
 * @param[in] local 局部補償點（m），來源不變。 / Local estimates (m), unchanged.
 * @param[in] model 模型補償點（m），來源不變。 / Model estimates (m), unchanged.
 * @param[in] maxEdge 三角形邊長上限（m）；長邊面直接略過。 / Maximum triangle edge length (m); longer triangles are omitted.
 * @return 網格體積（m³）、面積（m²）及面數；三角化失敗或無有效面時附 error。 / Mesh volume (m³), area (m²) and triangle counts; error on failed or empty triangulation.
 */
MeshVolumeResult calculateMeshVolume(const std::vector<Point>& measured,
    const std::vector<Point>& local={},const std::vector<Point>& model={},double maxEdge=.5);

/** @brief 柵格體積與資料覆蓋統計；僅實測積分不是可相加分量。 / Grid volume and coverage statistics; measured-only integral is not an additive component. */
struct VolumeResult {
    bool valid=false;
    QString error;
    static constexpr double cellSize=.1;
    double volume=0,measuredVolume=0,coveredArea=0,meanHeight=0;
    size_t occupiedCells=0,measuredCells=0,estimateOnlyCells=0,mixedCells=0;
    size_t measuredPoints=0,estimatedPoints=0,invalidPoints=0,belowGroundPoints=0;
};
/** @brief 積分原點對齊的 0.1 m XY 格平均離地高度，空格不補值。 / Integrate origin-aligned 0.1 m XY cells above normalized Z=0.
 * Each point (measured/local/model) has equal weight within its cell.
 * Empty cells are omitted, not filled. Below-ground heights are clipped to zero.
 * measuredVolume is a separate measured-only integral, not an additive component.
 * Use full post-ROI inputs before any display sampling; inputs remain unchanged.
 * @param[in] measured 完整保留實測點（m）；非預覽抽樣，來源不變。 / Full retained observations (m), not preview samples; unchanged.
 * @param[in] local 局部補償點（m），來源不變。 / Local estimates (m), unchanged.
 * @param[in] model 模型補償點（m），來源不變。 / Model estimates (m), unchanged.
 * @return 體積（m³）、覆蓋面積（m²）、僅實測積分與格數；無資料時無效。 / Volume (m³), covered area (m²), measured-only integral and cell counts; invalid without usable points.
 */
VolumeResult calculateGridVolume(const std::vector<Point>& measured,
    const std::vector<Point>& local={},const std::vector<Point>& model={});
