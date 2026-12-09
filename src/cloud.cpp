/**
 * @file cloud.cpp
 * @brief 點雲資料結構、PLY 讀取及完整流程串接。 / Cloud data, PLY loading and pipeline orchestration.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#include "cloud.h"
#include "roi.h"
#include "objects.h"
#include "walls.h"
#include "completion.h"
#include "volume.h"
#include <QtEndian>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <unordered_map>
namespace {
/** @brief PLY 欄位型別、名稱、位元組偏移與大小。 / PLY field name, type, byte offset and size. */
struct Property { std::string name, type; size_t offset, size; };
/**
 * @brief 將 PLY 標量型別別名映射為位元組數。 / Map a PLY scalar type alias to its byte width.
 * @param t PLY 型別名稱。 / PLY type name.
 * @return 1、2、4 或 8 位元組。 / Width of 1, 2, 4, or 8 bytes.
 * @throws std::runtime_error 遇到未支援型別。 / If the type is unsupported.
 */
size_t typeSize(const std::string &t) {
    if (t == "char" || t == "uchar" || t == "int8" || t == "uint8") return 1;
    if (t == "short" || t == "ushort" || t == "int16" || t == "uint16") return 2;
    if (t == "int" || t == "uint" || t == "float" || t == "int32" || t == "uint32" || t == "float32") return 4;
    if (t == "double" || t == "float64") return 8;
    throw std::runtime_error("Unsupported PLY scalar type: " + t);
}
/**
 * @brief 以指定端序解碼一個二進位標量。 / Decode one binary scalar with the specified byte order.
 * @param p 指向欄位第一個位元組，至少有 v.size 個可讀位元組。 / Field bytes; at least v.size bytes must be readable.
 * @param v 由已驗證標頭取得的型別描述。 / Type descriptor from the validated header.
 * @param little true 為小端，false 為大端。 / True for little endian, false for big endian.
 * @return 轉成 double 的欄位值。 / Field value converted to double.
 * @details 先轉換整數位元順序，再用 memcpy 還原浮點位元，避免未對齊讀取與別名問題。
 *          Normalize integer byte order, then restore floating-point bits with memcpy to avoid unaligned access and aliasing issues.
 */
double scalar(const char *p, const Property &v, bool little) {
    quint64 bits = 0;
    if (v.size == 1) bits = static_cast<unsigned char>(*p);
    if (v.size == 2) bits = little ? qFromLittleEndian<quint16>(p) : qFromBigEndian<quint16>(p);
    if (v.size == 4) bits = little ? qFromLittleEndian<quint32>(p) : qFromBigEndian<quint32>(p);
    if (v.size == 8) bits = little ? qFromLittleEndian<quint64>(p) : qFromBigEndian<quint64>(p);
    if (v.type == "float" || v.type == "float32") { quint32 b = bits; float f; std::memcpy(&f, &b, 4); return f; }
    if (v.type == "double" || v.type == "float64") { double d; std::memcpy(&d, &bits, 8); return d; }
    if (v.type == "char" || v.type == "int8") return static_cast<qint8>(bits);
    if (v.type == "short" || v.type == "int16") return static_cast<qint16>(bits);
    if (v.type == "int" || v.type == "int32") return static_cast<qint32>(bits);
    return static_cast<double>(bits);
}

/**
 * @brief 以等間隔索引產生顯示用抽樣，不改動處理資料。 / Subsample evenly spaced indices for preview without modifying processing data.
 * @param[in] p 完整來源點雲。 / Full source point cloud.
 * @param[in] limit 預覽點數上限；0 為無上限。 / Preview point cap; zero means unlimited.
 * @return 抽樣副本；不超過 limit，limit=0 時回傳全部。 / Sample copy capped by limit, or all points when limit is zero.
 */
std::vector<Point> sample(const std::vector<Point>& p,size_t limit) {
    const size_t n=limit?std::min(limit,p.size()):p.size();
    std::vector<Point> out; out.reserve(n);
    for(size_t i=0;i<n;++i) out.push_back(p[i*p.size()/n]);
    return out;
}
using Key=std::array<qint64,3>;
/** @brief 三維整數格索引雜湊器。 / Hash functor for 3-D integer cell keys. */
struct Hash {
    /**
     * @brief 混合三維整數格座標的雜湊值。 / Hash a three-dimensional integer cell key.
     * @param[in] k 三軸整數格索引。 / Three-axis integer cell indices.
     * @return 雜湊值，不保證唯一。 / Hash value, not guaranteed unique.
     */
    size_t operator()(const Key& k) const {
    size_t h=0; for(auto v:k) h^=std::hash<qint64>{}(v)+0x9e3779b9+(h<<6)+(h>>2); return h;
}};
}
/**
 * @cond IMPLEMENTATION_NOTES
 * @brief 以固定輸入的半徑鄰居數移除孤立點。 / Remove isolated points using neighbor counts on the frozen input.
 * @param[in,out] points 待過濾點雲；保留點的座標、強度與順序不變。 / Filtered in place; surviving coordinates, intensity and order are preserved.
 * @param[in] options 此階段設定；長度為公尺，角度另註。 / Stage options; lengths in meters unless otherwise specified.
 * @return 移除的點數。 / Number of removed points.
 * @endcond
 */
size_t removeRadiusOutliers(std::vector<Point>& points,const DenoiseOptions& options) {
    if(!options.enabled) return 0;
    if(!std::isfinite(options.radius)||options.radius<0.001||options.radius>100||!options.minNeighbors)
        throw std::runtime_error("Denoise radius must be 0.001..100 m and minimum neighbors > 0");
    // 以半徑為格距建立空間索引，每點僅查詢相鄰 27 格並以實際歐氏距離確認。
    // Radius-sized spatial hashing limits searches to 27 cells, followed by exact Euclidean checks.
    const size_t none=std::numeric_limits<size_t>::max();
    std::unordered_map<Key,size_t,Hash> heads;
    std::vector<size_t> next(points.size(),none);
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 將點座標轉為鄰域搜尋格索引。 / Convert point coordinates to neighborhood-search cell indices.
     * @param[in] p 輸入點或點雲（m）。 / Input point or point cloud (m).
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @return 整數格索引；過大或非有限座標可能拋出例外。 / Integer cell key; unsupported coordinates may throw.
     * @endcond
     */
    auto keyOf=[&](const Point& p) {
        Key key;const double xyz[]{p.x,p.y,p.z};
        for(int a=0;a<3;++a) {
            if(!std::isfinite(xyz[a])||std::abs(xyz[a])>1e15) throw std::runtime_error("Unsupported denoise coordinate");
            key[a]=qint64(std::floor(xyz[a]/options.radius));
        }
        return key;
    };
    for(size_t i=0;i<points.size();++i) {
        auto entry=heads.emplace(keyOf(points[i]),none).first;
        next[i]=entry->second;entry->second=i;
    }
    std::vector<unsigned char> keep(points.size(),0);
    const double radius2=options.radius*options.radius;
    for(size_t i=0;i<points.size();++i) {
        const auto key=keyOf(points[i]);const auto& p=points[i];size_t neighbors=0;
        for(int x=-1;x<=1&&neighbors<options.minNeighbors;++x)
        for(int y=-1;y<=1&&neighbors<options.minNeighbors;++y)
        for(int z=-1;z<=1&&neighbors<options.minNeighbors;++z) {
            auto entry=heads.find({key[0]+x,key[1]+y,key[2]+z});
            if(entry==heads.end())continue;
            for(size_t j=entry->second;j!=none&&neighbors<options.minNeighbors;j=next[j]) {
                if(i==j)continue;
                const auto& q=points[j];double dx=double(p.x)-q.x,dy=double(p.y)-q.y,dz=double(p.z)-q.z;
                if(dx*dx+dy*dy+dz*dz<=radius2)++neighbors;
            }
        }
        keep[i]=neighbors>=options.minNeighbors;
    }
    size_t retained=0;
    for(size_t i=0;i<points.size();++i)if(keep[i])points[retained++]=points[i];
    const size_t removed=points.size()-retained;points.resize(retained);return removed;
}
/**
 * @cond IMPLEMENTATION_NOTES
 * @brief 計算原點對齊的 0.1 m 三維體素質心。 / Compute origin-aligned 0.1 m voxel centroids.
 * @param[in] points 完整來源點雲（m），保留供幾何限制，不受預覽抽樣影響。 / Full source cloud (m), retained for geometric constraints and independent of preview sampling.
 * @return 每體素一點；僅平均有限強度，缺失強度維持 NaN。 / One centroid per voxel; average finite intensities, otherwise NaN.
 * @endcond
 */
std::vector<Point> voxelDownsample(const std::vector<Point>& points) {
    /** @brief 單格的量測／累積統計暫存。 / Per-cell measurements or accumulated statistics. */
    struct Cell { double x=0,y=0,z=0,intensity=0; size_t n=0,ni=0; };
    std::unordered_map<Key,size_t,Hash> index;
    std::vector<Cell> cells;
    // 使用 floor 保留負座標邊界；依第一次出現順序輸出，避免 hash 迭代不穩定。
    // Floor handles negative coordinates; first-seen ordering makes output deterministic.
    for(const auto& p:points) {
        if(!std::isfinite(p.x)||!std::isfinite(p.y)||!std::isfinite(p.z)) continue;
        Key key; const double xyz[]{p.x,p.y,p.z};
        for(int a=0;a<3;++a) {
            if(std::abs(xyz[a])>1e15) throw std::runtime_error("Coordinate exceeds supported range");
            key[a]=qint64(std::floor(xyz[a]/0.1));
        }
        auto inserted=index.emplace(key,cells.size());
        if(inserted.second) cells.emplace_back();
        auto& c=cells[inserted.first->second];
        c.x+=p.x; c.y+=p.y; c.z+=p.z; ++c.n;
        if(std::isfinite(p.intensity)) {c.intensity+=p.intensity; ++c.ni;}
    }
    std::vector<Point> out; out.reserve(cells.size());
    for(const auto& c:cells) {
        Point p{float(c.x/c.n),float(c.y/c.n),float(c.z/c.n)};
        if(c.ni) p.intensity=float(c.intensity/c.ni);
        out.push_back(p);
    }
    return out;
}
/**
 * @cond IMPLEMENTATION_NOTES
 * @brief 讀取 PLY 並串接去雜點、地面、牆面、ROI、補償及體積估計。 / Load PLY and run denoising, ground, walls, ROI, completion and volume estimation.
 * @param[in] path 來源 PLY 路徑，支援 ASCII 及雙端序 binary。 / Source ASCII or either-endian binary PLY path.
 * @param[in] displayLimit 每側預覽上限；0 表示全部，不影響匯出或體積。 / Per-pane preview cap; zero means all, without affecting export or volume.
 * @param[in] denoise 原始及體素後去雜點設定。 / Raw and post-voxel denoising options.
 * @param[in] alignGround 是否估計地面並執行剛體歸零。 / Whether to estimate and rigidly normalize ground.
 * @param[in] roiOptions ROI 設定；nullptr 使用預設值。 / ROI options; null selects defaults.
 * @param[in] wallOptions 牆面設定；nullptr 使用預設值。 / Wall options; null selects defaults.
 * @param[in] completionOptions 補償設定；nullptr 使用預設值。 / Completion options; null selects defaults.
 * @return 完整處理點、預覽、各步驟報告；例外轉存 error，來源檔不變。 / Full processed points, previews and stage reports; exceptions become error, source file is unchanged.
 * @endcond
 */
Cloud processCloud(const QString& path,size_t displayLimit,const DenoiseOptions& denoise,bool alignGround,const RoiOptions* roiOptions,const WallOptions* wallOptions,const CompletionOptions* completionOptions) {
    Cloud result;
    try {
        std::ifstream in(path.toStdString(), std::ios::binary);
        if (!in) throw std::runtime_error("Cannot open PLY");
        /** @brief 步驟 2：確認 PLY 識別行。 / Step 2: verify the PLY signature line.
         * 接受 LF 與 CRLF；getline 移除 LF，但 CRLF 可能留下 CR。
         * Accept LF and CRLF; getline removes LF but may leave CR.
         */
        std::string line, format, element;
        std::getline(in, line);
        if (line != "ply" && line != "ply\r") throw std::runtime_error("Not a PLY file");
        /** @brief 步驟 3：準備標頭解析狀態。 / Step 3: prepare header parsing state.
         * props 保留 vertex 屬性順序；count 是宣告點數，stride 是單筆二進位記錄長度。
         * props preserves vertex property order; count is the declared vertex count and stride is the binary record size.
         * ended 確認標頭結束，vertexSeen 防止重複宣告 vertex。
         * ended tracks the header terminator; vertexSeen rejects duplicate vertex declarations.
         */
        std::vector<Property> props;
        size_t count = 0, stride = 0;
        bool ended = false, vertexSeen = false;
        /** @brief 步驟 4：逐行讀取標頭，直到 end_header。 / Step 4: read header lines through end_header.
         * format 決定資料解碼方式；未處理的標籤（例如 comment）會自然略過。
         * format selects the decoder; unhandled tags such as comment are naturally ignored.
         */
        while (std::getline(in, line)) {
            std::istringstream row(line);
            std::string tag; row >> tag;
            if (tag == "end_header") { ended = true; break; }
            if (tag == "format") row >> format;
            /** @brief 步驟 4a：追蹤目前 element 與其數量。 / Step 4a: track the current element and its count.
             * 本讀取器不跳過 vertex 前的資料區，因此要求 vertex 為第一個非空 element。
             * This reader does not skip preceding data sections, so vertex must be the first non-empty element.
             * vertex 後的 face 等 element 不需讀取；本程式只使用點座標。
             * Later elements such as faces need not be read because only point coordinates are used.
             */
            if (tag == "element") {
                size_t n; if (!(row >> element >> n)) throw std::runtime_error("Invalid element header");
                if (element == "vertex") {
                    if (vertexSeen) throw std::runtime_error("Duplicate vertex element");
                    count = n; vertexSeen = true;
                } else if (!vertexSeen && n) throw std::runtime_error("Vertex must be the first non-empty element");
            }
            /** @brief 步驟 4b：建立 vertex 欄位配置。 / Step 4b: build the vertex field layout.
             * 記錄所有標量欄位，包含 intensity/RGB，才能正確計算 XYZ 的位移與 stride。
             * Record every scalar field, including intensity/RGB, to compute correct XYZ offsets and stride.
             * list 長度可變，無法使用固定 stride，因此明確拒絕。
             * Lists have variable length and cannot use a fixed stride, so they are explicitly rejected.
             */
            if (tag == "property" && element == "vertex") {
                std::string type, name; row >> type >> name;
                if (type == "list") throw std::runtime_error("List properties in vertices are unsupported");
                size_t size = typeSize(type);
                props.push_back({name, type, stride, size}); stride += size;
            }
        }
        /** @brief 步驟 5：驗證標頭完整性與編碼。 / Step 5: validate header completeness and encoding.
         * 必須有非空 vertex、end_header，以及支援的 ASCII／二進位格式。
         * Require a non-empty vertex element, end_header, and a supported ASCII/binary format.
         */
        if (!ended || !vertexSeen || !count) throw std::runtime_error("Missing or empty vertex element");
        if (format != "ascii" && format != "binary_little_endian" && format != "binary_big_endian")
            throw std::runtime_error("Unsupported PLY format");
        /** @brief 步驟 6：依名稱找出 XYZ 欄位索引。 / Step 6: locate XYZ property indices by name.
         * 不假設 XYZ 是前三欄或固定排列；-1 表示必要欄位尚未找到。
         * XYZ need not be the first three fields or in a fixed order; -1 marks a missing required field.
         */
        std::array<int, 3> xyz{-1, -1, -1};
        int intensityIndex = -1;
        for (size_t i = 0; i < props.size(); ++i) {
            if (props[i].name == "x") xyz[0] = i;
            if (props[i].name == "y") xyz[1] = i;
            if (props[i].name == "z") xyz[2] = i;
            if (props[i].name == "intensity" || (intensityIndex < 0 && props[i].name == "scalar_intensity")) intensityIndex = int(i);
        }
        if (*std::min_element(xyz.begin(), xyz.end()) < 0) throw std::runtime_error("Missing x/y/z properties");
        /** @brief 步驟 7：預留完整 XYZ 工作陣列。 / Step 7: reserve the full XYZ working array.
         * 依標頭點數一次 reserve，減少讀取時擴容；無效點會使實際大小小於宣告數量。
         * Reserve once from the header count to reduce reallocations; invalid points may reduce the actual size.
         */
        std::vector<Point> points; points.reserve(count);
        /** @brief 步驟 8：共用的座標驗證與寫入流程。 / Step 8: shared coordinate validation and append path.
         * 任一座標為 NaN/Inf 就略過整個點；超出範圍則報錯，避免體素整數索引溢位。
         * Skip the entire point if any coordinate is NaN/Inf; reject excessive magnitudes to protect integer voxel indexing.
         * 驗證後轉為 float32 XYZ；邊界由第一個有效點開始。
         * Convert accepted coordinates to float32 XYZ; initialize bounds from the first valid point.
         */
        /** @brief 額外讀取 intensity；缺值或超出 float32 範圍時保留 NaN，並以完整資料更新色階範圍。
         *         Also read intensity; missing/out-of-float32-range values remain NaN, and full input data determines color ranges.
         */
        /**
         * @cond LOCAL_CALLBACKS
         * @brief 驗證解碼點並累積原始點與顯示範圍，缺少強度維持 NaN。 / Validate decoded points and accumulate source points and display bounds, preserving missing intensity as NaN.
         * @param[in] v 解碼後 XYZ（m），尚未轉為 float。 / Decoded XYZ (m), before float conversion.
         * @param[in] intensity 實測強度；未知可為 NaN。 / Measured intensity; NaN if unknown.
         * @par 輸入與捕獲 / Input and captures
         * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
         * @par 輸出與副作用 / Output and effects
         * 無回傳值；依上述功能更新捕獲的容器、狀態或繪圖輸出。 / No return value; updates captured containers, state or rendering as described above.
         * @endcond
         */
        auto append = [&](const std::array<double, 3> &v, double intensity) {
            for (double x : v) {
                if (!std::isfinite(x)) return; // discard NaN/Inf points
                if (std::abs(x) > 1e15) throw std::runtime_error("Coordinate exceeds supported range");
            }
            Point p{float(v[0]), float(v[1]), float(v[2])};
            if (std::isfinite(intensity) && std::abs(intensity) <= std::numeric_limits<float>::max()) {
                p.intensity = float(intensity);
                if (!result.hasIntensity) result.intensityMin = result.intensityMax = p.intensity;
                result.intensityMin = std::min(result.intensityMin, p.intensity);
                result.intensityMax = std::max(result.intensityMax, p.intensity);
                result.hasIntensity = true;
            }
            if (points.empty()) result.zMin = result.zMax = p.z;
            result.zMin = std::min(result.zMin, p.z);
            result.zMax = std::max(result.zMax, p.z);
            if (points.empty()) result.low = result.high = p;
            points.push_back(p);
            result.low = {std::min(result.low.x, p.x), std::min(result.low.y, p.y), std::min(result.low.z, p.z)};
            result.high = {std::max(result.high.x, p.x), std::max(result.high.y, p.y), std::max(result.high.z, p.z)};
        };
        /** @brief 步驟 9：依資料編碼選擇讀取分支。 / Step 9: select the input path by encoding. */
        if (format == "ascii") {
            /** @brief 步驟 9a：ASCII 每行解析一筆 vertex。 / Step 9a: parse one ASCII vertex per line.
             * 依屬性數讀完所有欄位，確認 token 完整轉成數字，將 XYZ 放入 v，另外保存 intensity。
             * Consume all declared fields, require complete numeric token conversion, copy XYZ into v, and retain intensity separately.
             * 缺行、缺欄或數值格式錯誤會失敗；合法 NaN/Inf 交由 append 排除。
             * Missing lines/fields or malformed numbers fail; valid NaN/Inf tokens are filtered by append.
             */
            for (size_t i = 0; i < count; ++i) {
                if (!std::getline(in, line)) throw std::runtime_error("Truncated ASCII PLY");
                std::istringstream row(line); std::array<double, 3> v{};
                double intensity = std::numeric_limits<double>::quiet_NaN();
                for (size_t j = 0; j < props.size(); ++j) {
                    std::string token; if (!(row >> token)) throw std::runtime_error("Invalid ASCII vertex");
                    size_t used = 0; double value = std::stod(token, &used);
                    if (used != token.size()) throw std::runtime_error("Invalid scalar");
                    for (int a = 0; a < 3; ++a) if (int(j) == xyz[a]) v[a] = value;
                    if (int(j) == intensityIndex) intensity = value;
                }
                append(v, intensity);
            }
        } else {
            /** @brief 步驟 9b：二進位資料分批讀取。 / Step 9b: read binary records in batches.
             * 每批最多 65,536 筆，避免為整個原始檔配置位元組緩衝；尾批可較小。
             * Read at most 65,536 records per batch instead of buffering the entire raw file; the final batch may be smaller.
             */
            constexpr size_t batch = 65536;
            std::vector<char> buffer(batch * stride);
            for (size_t i = 0; i < count;) {
                size_t n = std::min(batch, count - i), bytes = n * stride;
                if (!in.read(buffer.data(), bytes)) throw std::runtime_error("Truncated binary PLY");
                /** @brief 步驟 9c：依記錄起點與欄位位移解碼 XYZ 與強度。 / Step 9c: decode XYZ and intensity using record starts and field offsets.
                 * j * stride 找到第 j 筆，p.offset 找到軸欄位，再由 scalar 處理型別與端序。
                 * j * stride locates record j, p.offset locates the axis field, and scalar handles its type and byte order.
                 */
                for (size_t j = 0; j < n; ++j) {
                    std::array<double, 3> v{};
                    for (int a = 0; a < 3; ++a) {
                        const auto &p = props[xyz[a]];
                        v[a] = scalar(buffer.data() + j * stride + p.offset, p, format == "binary_little_endian");
                    }
                    double intensity = std::numeric_limits<double>::quiet_NaN();
                    if (intensityIndex >= 0) {
                        const auto &p = props[intensityIndex];
                        intensity = scalar(buffer.data() + j * stride + p.offset, p, format == "binary_little_endian");
                    }
                    append(v, intensity);
                }
                i += n;
            }
        }

        if(points.empty()) throw std::runtime_error("No finite points");
        result.originalCount=points.size(); result.before=sample(points,displayLimit);
        // 先用完整原始量測判斷局部密度，再降取樣，避免體素化改變鄰居數。
        // Filter complete measurements first; voxelization would change neighborhood support.
        result.noiseRemoved=removeRadiusOutliers(points,denoise);
        result.denoisedCount=points.size();
        auto reduced=voxelDownsample(points);
        result.reducedCount=reduced.size();
        if(alignGround) {
            result.ground=estimateGround(reduced);
            if(result.ground.valid) {
                normalizeGround(reduced,result.ground);
                // 同一剛體轉換套用左右側，處理前仍保留原始點，不刪除地面以下點。
                // Apply the identical rigid transform to both panes; never clip below-ground measurements.
                normalizeGround(result.before,result.ground);
                std::vector<Point> corners;
                for(float x:{result.low.x,result.high.x})for(float y:{result.low.y,result.high.y})for(float z:{result.low.z,result.high.z})corners.push_back({x,y,z});
                normalizeGround(corners,result.ground);result.low=result.high=corners.front();
                for(const auto& p:corners) {
                    result.low={std::min(result.low.x,p.x),std::min(result.low.y,p.y),std::min(result.low.z,p.z)};
                    result.high={std::max(result.high.x,p.x),std::max(result.high.y,p.y),std::max(result.high.z,p.z)};
                }
                result.zMin=result.low.z;result.zMax=result.high.z;
            }
        }
        // 地面歸零後才找直立牆面；必須在 ROI 之前去除牆面並建立格網屏障。
        // Ground-normalized vertical walls are removed before ROI; their footprints block morphology.
        const WallOptions wallSettings=wallOptions?*wallOptions:WallOptions{};
        if(wallSettings.enabled) {
            result.walls=std::make_shared<WallReport>();
            if(result.ground.valid)*result.walls=detectAndRemoveWalls(reduced,wallSettings);
            else result.walls->error="牆面偵測需要有效地面；保留原資料";
        }
        result.wallFilteredCount=reduced.size();
        const CompletionOptions completionSettings=completionOptions?*completionOptions:CompletionOptions{};
        const RoiOptions roiSettings=roiOptions?*roiOptions:RoiOptions{};
        std::shared_ptr<RoiResult> preliminaryRoi;
        if(result.walls&&result.ground.valid&&wallSettings.connectGaps&&result.walls->runs.size()>=2) {
            // 初步 ROI 只提供牆線補接的單側料堆支撐；推估牆加入後重新計算最終 ROI。
            // Preliminary ROI supplies one-sided pile evidence; recompute the final ROI after adding inferred walls.
            // 牆線單側支撐維持保守核心，避免最終側坡／坡腳恢復改變既有牆補接。
            // Preserve conservative wall evidence independently of final measured-flank recovery.
            auto wallRoiSettings=roiSettings;wallRoiSettings.recoverMeasuredBoundary=false;
            preliminaryRoi=std::make_shared<RoiResult>(extractPileRoi(reduced,wallRoiSettings,result.walls.get()));
            std::vector<Point> support;size_t count=0;
            if(preliminaryRoi->valid) {
                for(const auto& p:reduced)if(p.z>=roiSettings.minHeight&&preliminaryRoi->contains(p))++count;
                size_t stride=std::max<size_t>(1,(count+3999)/4000),seen=0;
                for(const auto& p:reduced)if(p.z>=roiSettings.minHeight&&preliminaryRoi->contains(p)){if(seen++%stride==0)support.push_back(p);}
            }
            connectWallEndpoints(*result.walls,wallSettings,support);
            refineInferredWallContacts(reduced,*result.walls);
            result.wallFilteredCount=reduced.size();
        }
        if(wallSettings.enabled&&result.ground.valid){refineWallResiduals(reduced,*result.walls);result.wallFilteredCount=reduced.size();}
        // Preserve complete measurements for ground/wall inference first. Then
        // reject detached voxel-scale speckle before final ROI/completion.
        if(denoise.enabled&&denoise.componentFilter&&denoise.denseComponentsOnly&&
           (result.reducedCount==0||double(result.denoisedCount)/double(result.reducedCount)<5.)) {
            result.componentDenoise.attempted=true;
            result.componentDenoise.message="體素平均原始支撐不足 5 點，沿用原始半徑去雜點";
        }else {
            auto voxelDenoise=denoise;
            voxelDenoise.surfaceFilter=denoise.surfaceFilter&&result.ground.valid;
            result.componentDenoise=removeSmallDisconnectedComponents(reduced,voxelDenoise);
        }
        result.voxelFilteredCount=reduced.size();
        if(roiSettings.enabled) {
            result.roi=std::make_shared<RoiResult>();
            if(!result.ground.valid)result.roi->error="ROI 需要有效的地面歸零座標；保留完整結果";
            else {
                if(preliminaryRoi&&!roiSettings.recoverMeasuredBoundary&&result.walls->inferredCount==0&&result.componentDenoise.removedCount==0)*result.roi=*preliminaryRoi;
                else *result.roi=extractPileRoi(reduced,roiSettings,result.walls.get());
                if(result.roi->valid&&roiSettings.excludeObjects)excludeRigidObjects(reduced,*result.roi,roiSettings.keepHeight);
                if(result.roi->valid) {
                    // 保留完整去牆資料供重建：ROI 外的空地與量測可限制缺失背側，不能先裁掉。
                    // Complete before ROI cropping; surrounding ground/measurements constrain the unseen side.
                    const CompletionOptions& settings=completionSettings;
                    if(settings.enabled) {
                        result.completion=std::make_shared<CompletionResult>(completePile(reduced,*result.roi,result.walls.get(),settings));
                        if(result.completion->valid) {
                            // 稀疏支點與細補償使用同一逐點成員，避免模型採用後量測又被裁掉。
                            // Keep the exact sparse observations used by fine completion through final cropping.
                            for(const auto* group:{&result.completion->sparseMeasurements,&result.completion->recoveredIslandMeasurements})for(const auto& p:*group){
                                result.roi->islandPoints.insert({p.x,p.y,p.z});
                                result.roi->islandFootprint.insert({int64_t(std::floor(p.x/.1)),int64_t(std::floor(p.y/.1))});
                            }
                            if(!result.completion->sparseMeasurements.empty()||!result.completion->recoveredIslandMeasurements.empty())refreshRoiStatistics(reduced,*result.roi,roiSettings.keepHeight);
                            recoverMeasuredSurfaceIslands(reduced,*result.roi,*result.completion,result.walls.get(),roiSettings.keepHeight);
                            result.localFill=sample(result.completion->local,displayLimit);
                            result.modelFill=sample(result.completion->model,displayLimit);
                            if(settings.validate)result.completionValidation=std::make_shared<CompletionValidation>(validatePileCompletion(reduced,*result.roi,result.walls.get(),settings));
                        }
                    }
                    result.zMin=0;result.zMax=result.roi->high.z;
                    if(result.completion&&result.completion->valid)result.zMax=std::max(result.zMax,result.completion->high.z);
                    reduced.erase(std::remove_if(reduced.begin(),reduced.end(),
                    /**
                     * @cond LOCAL_CALLBACKS
                     * @brief 辨識高度不足或位於最終 ROI 外的量測點。 / Identify low observations or points outside the final ROI.
                     * @param[in] p 輸入點或點雲（m）。 / Input point or point cloud (m).
                     * @par 輸入與捕獲 / Input and captures
                     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
                     * @return 應從料堆量測結果移除時為 true。 / True if excluded from pile observations.
                     * @endcond
                     */
                    [&](const Point& p){
                        return p.z<roiSettings.keepHeight||!result.roi->contains(p);
                    }),reduced.end());
                }
            }
        }
        if(completionSettings.enabled&&!result.completion) {
            result.completion=std::make_shared<CompletionResult>();
            result.completion->error="補償需要有效地面及開啟單一料堆 ROI";
        }
        // Integrate the full rendered pile domain, including completion outside
        // measured ROI. Preview caps and layer visibility never change volume.
        result.volume=std::make_shared<VolumeResult>();
        if(!result.ground.valid||!result.roi||!result.roi->valid)result.volume->error="體積計算需要有效地面歸零與料堆 ROI";
        else if(result.completion&&result.completion->valid)
            *result.volume=calculateGridVolume(reduced,result.completion->local,result.completion->model);
        else *result.volume=calculateGridVolume(reduced);
        result.meshVolume=std::make_shared<MeshVolumeResult>();
        if(!result.ground.valid||!result.roi||!result.roi->valid)result.meshVolume->error="網格體積需要有效地面歸零與料堆 ROI";
        else if(result.completion&&result.completion->valid)
            *result.meshVolume=calculateMeshVolume(reduced,result.completion->local,result.completion->model);
        else *result.meshVolume=calculateMeshVolume(reduced);
        result.after=sample(reduced,displayLimit);
        result.processed=std::move(reduced);
    } catch(const std::exception& e) {result.error=QString::fromUtf8(e.what());}
    return result;
}
