/**
 * @file ply_export.cpp
 * @brief 完整處理點雲 XYZ／強度的原子 PLY 匯出。 / Atomic PLY export of full processed XYZ/intensity data.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#include "ply_export.h"
#include "completion.h"
#include <QDataStream>
#include <QSaveFile>
#include <cmath>
#include <stdexcept>

/**
 * @cond IMPLEMENTATION_NOTES
 * @brief 以原子寫入匯出完整處理點及補點，保留 XYZ 與強度。 / Atomically export full processed and completed XYZ/intensity points.
 * @param[in] path 輸出 PLY 路徑，採 binary little-endian float32。 / Destination binary little-endian float32 PLY path.
 * @param[in] cloud 完整處理資料；有效補償一併輸出，未知強度維持 NaN。 / Full processed data including valid completion; unknown intensity remains NaN.
 * @return 寫出的總點數；失敗拋出 std::runtime_error，來源點雲不變。 / Total written point count; throws std::runtime_error on failure, input cloud unchanged.
 * @endcond
 */
size_t exportProcessedPly(const QString& path,const Cloud& cloud) {
    if(!cloud.error.isEmpty())throw std::runtime_error("無法匯出處理失敗的點雲");
    const std::vector<Point> empty;
    const auto& local=cloud.completion&&cloud.completion->valid?cloud.completion->local:empty;
    const auto& model=cloud.completion&&cloud.completion->valid?cloud.completion->model:empty;
    const size_t count=cloud.processed.size()+local.size()+model.size();
    if(!count)throw std::runtime_error("沒有可匯出的處理後點雲");
    for(const auto* group:{&cloud.processed,&local,&model})for(const auto& p:*group)
        if(!std::isfinite(p.x)||!std::isfinite(p.y)||!std::isfinite(p.z))throw std::runtime_error("匯出點雲含無效 XYZ");
    QSaveFile file(path);
    if(!file.open(QIODevice::WriteOnly))throw std::runtime_error(file.errorString().toStdString());
    const QByteArray header="ply\nformat binary_little_endian 1.0\n"
        "comment Processed measurements plus local and model completion; coordinates in meters\n"
        "comment Unknown intensity is NaN; synthetic points have no measured intensity\n"
        +QByteArray(cloud.ground.valid?"comment Ground-normalized coordinates; ground Z=0\n":"comment Coordinates retained in source frame\n")
        +"element vertex "+QByteArray::number(qulonglong(count))+"\n"
        "property float x\nproperty float y\nproperty float z\nproperty float intensity\nend_header\n";
    if(file.write(header)!=header.size())throw std::runtime_error(file.errorString().toStdString());
    QDataStream stream(&file);stream.setByteOrder(QDataStream::LittleEndian);stream.setFloatingPointPrecision(QDataStream::SinglePrecision);
    for(const auto* group:{&cloud.processed,&local,&model})for(const auto& p:*group)
        stream<<p.x<<p.y<<p.z<<(std::isfinite(p.intensity)?p.intensity:std::numeric_limits<float>::quiet_NaN());
    if(stream.status()!=QDataStream::Ok)throw std::runtime_error("PLY 點資料寫入失敗");
    if(!file.commit())throw std::runtime_error(file.errorString().toStdString());
    return count;
}
