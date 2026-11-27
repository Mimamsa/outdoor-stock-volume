# Outdoor Stock Volume｜室外料堆點雲處理與體積估算

Outdoor Stock Volume 是一套以 **PLY 點雲為輸入，完成室外料堆分離、缺測料面補償與體積估算**的桌面工具。它將去雜點、地面歸零、擋牆辨識、料堆範圍擷取及曲面重建整合成同一條處理流程，並透過左右並列視窗，讓使用者直接比較原始掃描與處理結果。

本專案針對室外堆料常見的量測情境設計：掃描中同時包含地面、擋牆與工程車，料堆可能靠牆，也可能因為只能沿側面以「ㄇ」字形路徑掃描，使頂部與背面留下大片缺測。處理流程先利用量測幾何找出料堆及環境限制，再依鄰近料面與整體形狀推估缺口，最後以 **0.1 m XY 柵格積分**與 **三角網格積分**兩種方式計算體積，供使用者比較覆蓋與估算差異。

使用者可以在介面中檢視 ROI、牆面與不同來源的補償料面，查看各階段統計，匯出含 XYZ 與強度的處理後點雲，或擷取並列比較圖片。另提供無視窗命令列模式，可逐份處理整個目錄的 PLY，方便驗證參數與檢查多筆掃描。

本工具以 **C++17、Qt5、OpenGL、Eigen3 與 Qhull**實作。每份掃描以一個主要料堆為處理目標，可包含相連或鄰近的小堆；不進行跨掃描配準與融合。補償料面屬於幾何推估，介面會將它與保留的實測料面分開呈現，方便核對體積所依據的資料。

**第一次使用：** 先依下方說明建置並開啟一份 PLY。若要理解算法與參數，請閱讀獨立的 **[點雲處理與體積計算流程](docs/pipeline.md)**；該文件包含流程總覽、逐步輸入／輸出、預設值、體積公式與失敗條件。

## 主要功能

| 功能 | 說明 |
|---|---|
| 點雲讀取與去雜點 | 支援 ASCII 與雙端序 binary PLY，結合原始半徑過濾、條件式體素小群與局部表面離群檢查 |
| 固定尺度降取樣 | 以 0.1 m 三維體素質心降低點數，平均體素內的有限強度 |
| 地平面估計與歸零 | 穩健估計地面，透過剛體旋轉及平移對齊至 Z=0 |
| 牆面偵測與補接 | 辨識有限擋牆、精修殘牆，並在支撐足夠時以直線補接未掃到的牆端點 |
| 自動料堆 ROI | 利用離地支撐與連通性圈定料堆，調整小料堆核心尺度並恢復有量測支撐的坡腳 |
| 疑似工程車排除 | 依分離群的屋頂與垂直面幾何證據，保守排除疑似剛性物件 |
| 缺測料面補償 | 結合形狀先驗、局部曲面及小孔／大孔／靠牆接縫補償，保持保留的實測點不動 |
| 平頂與側坡控制 | 先進行料面與截面平直化，再用實測自由側坡估計的角度施加柔性上限，保護平頂 |
| 雙算法體積估算 | 並列顯示 0.1 m 柵格與 XY Delaunay 三角網格體積，以及面積、均高等統計 |
| 結果檢視與匯出 | 同步相機比較、補點圖層切換、完整處理點雲 PLY 匯出、拍照模式及 PNG 擷取 |
| 無視窗驗證 | 以 `--check` 逐檔處理單一檔案或目錄，輸出各階段統計與體積 |

## 處理流程概要

```text
PLY 點雲
  → 原始半徑去雜點 → 0.1 m 體素降取樣 → 地平面估計與歸零
  → 牆面偵測、端點補接與接觸精修 → 條件式體素去雜點
  → 最終料堆 ROI 與疑似剛性物件排除
  → 粗曲面補償、平直化與柔性側坡限制
  → 小孔、大孔與靠牆接縫補償 → 裁切實測料堆
  → 柵格／三角網格體積 → 視覺化、點雲匯出與圖片擷取
```

牆線補接可使用初步 ROI 提供支撐。補償前會保留周圍量測，使已知空地、牆面與物件占地能限制推估範圍；補償完成後才裁出最終實測料堆。各階段的條件分支與資料流見[完整流程文件](docs/pipeline.md)。

## 輸入資料與適用條件

- **格式與屬性：** PLY 必須包含 `x`、`y`、`z`，強度可為 `intensity` 或 CloudCompare 的 `scalar_intensity`；缺少強度仍可處理。支援 ASCII、binary little-endian 與 binary big-endian。後續 face 元素不作既有網格輸入。
- **座標系：** 單位須為公尺，輸入大致以 Z 向上。程式不自動判斷公尺或毫米；大型全域座標宜先轉為局部座標。
- **場景：** 以單一主要料堆為目標，周圍可有地面、有限擋牆及分離物件。地面與側坡需要有足夠量測支撐，才能可靠地估計底面與缺測料面。
- **幾何假設：** 補償與體積以 XY 上的料面高度場為基礎，適合一般堆料外表面；懸挑、洞穴或同一 XY 上有多層結構時，無法用這個表示完整描述。
- **PLY 限制：** vertex 須為第一個非空 element，且不支援 vertex 的變長 list 屬性；非有限 XYZ 會略過，截斷或必要欄位缺失會回報錯誤。

原始 PLY 不會因載入或處理而被修改。驗證資料可自行放入 `validdata/`；該資料夾不納入版控，建置與合成測試不依賴這些大型掃描。

## 建置與測試

需求如下；以下提供 Linux 下的 Ubuntu／Debian 建置方式。

| 項目 | 需求 |
|---|---|
| 編譯器 | 支援 C++17 |
| CMake | 3.16 以上 |
| Qt | Qt5 5.12 以上，包含 Core、Widgets、Gui、Concurrent |
| 數值與幾何函式庫 | Eigen3 3.3 以上、Qhull（reentrant） |
| 視覺化 | 桌面環境與 OpenGL 3.3 |
| 程式參考文件 | Doxygen，選用 |

安裝建置依賴：

```bash
sudo apt install build-essential cmake qtbase5-dev libgl1-mesa-dev libeigen3-dev libqhull-dev
```

在專案根目錄設定、編譯並執行合成回歸測試：

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j2
ctest --test-dir build --output-on-failure
```

主程式產生於 `build/pointcloud_compare`。目前有 16 組非 GUI 測試，涵蓋 PLY、去雜點、ROI、牆面、物件排除、補償與體積；真正的 OpenGL 視窗生命週期驗證需另外在桌面環境執行，方式見[流程文件的驗證說明](docs/pipeline.md#7-失敗與驗證的解讀)。

## 快速開始

### 桌面操作

```bash
# 開啟視窗，按「開啟 PLY」選擇掃描
./build/pointcloud_compare

# 啟動時直接載入一份掃描；請換成自己的檔案路徑
./build/pointcloud_compare validdata/20261030_CokeStockpile_3_5cm.ply
```

載入完成後，先比較左右料面、ROI 與牆面邊界，再查看上方體積及「詳細資訊」。確認結果後，可使用「匯出 PLY」保存完整處理點雲，或用「拍照模式」搭配「擷取照片」保存比較畫面。

### 無視窗逐檔檢查

```bash
# 處理單一檔案
./build/pointcloud_compare --check validdata/20261030_CokeStockpile_3_5cm.ply

# 處理目錄內所有 PLY，輸出各檔案統計與體積
./build/pointcloud_compare --check validdata

# 查看全部選項；無桌面環境也請保留 --check
./build/pointcloud_compare --check --help
```

GUI 指定目錄時只開啟排序後第一份 PLY，其餘檔案透過「開啟 PLY」切換；`--check` 處理目錄內所有 PLY，**不遞迴、不融合不同掃描**。無視窗模式輸出檢查結果，不會自動儲存處理後 PLY 或圖片；匯出與擷取由 GUI 按鈕操作。

## 介面與輸出

### 點雲比較與操作

左窗顯示原始量測，右窗顯示處理後料堆與分色補償；兩側共用相機，地面歸零成功時使用相同座標轉換。處理後的實測點以高度色階顯示，局部補償為青色，模型補償為橘黃色。

| 操作 | 功能 |
|---|---|
| 左鍵拖曳 | 旋轉共用相機 |
| 右鍵或 Shift＋左鍵拖曳 | 平移 |
| 滾輪 | 縮放 |
| 雙擊或「重設視角」 | 重新取景 |
| 局部／模型勾選框 | 切換對應補點圖層，不改變體積或匯出資料 |
| 「詳細資訊」 | 查看點數、地面誤差、ROI、牆面、物件、補償及體積統計 |

重要結果集中在上方灰色區域，左右世界座標軸長度固定為 1 m。大量點雲會限制預覽點數，**體積計算與 PLY 匯出仍使用完整處理資料**。

### PLY 匯出

按「開啟 PLY」旁的「匯出 PLY」，預設檔名為 `原檔名_processed.ply`。輸出包含完整保留實測點與有效的局部／模型補點，格式為 **binary little-endian PLY**，`x`、`y`、`z`、`intensity` 四欄皆為 float32。

座標採處理後座標系，地面歸零成功時 Z=0。實測強度為體素內有限強度的平均；來源缺少強度或屬於補償點時，強度為 NaN。輸出不另附實測／局部／模型分類欄位，若需辨識三類資料，應同時參考介面及處理報告。

### 拍照模式與圖片擷取

「拍照模式」預設關閉。勾選後僅隱藏視覺化窗內文字、世界原點座標軸及左下角地面歸零方向圖；點雲、地面網格、ROI／牆面／物件／補償線框及補點圖層維持原有顯示。

「擷取照片」將目前左右視窗並列存成一張 PNG，只擷取視覺化區域，不含上方工具列。圖片保留當前相機、縮放、補點圖層及拍照模式，採視窗實際像素解析度（含高 DPI），預設檔名為 `原檔名_comparison.png`。

## 體積結果如何解讀

兩種體積都使用地面歸零後的完整實測 ROI 與可用補償點，底面皆為 Z=0。

| 方法 | 計算方式 |
|---|---|
| 0.1 m 柵格 | 將 XY 分成 0.1×0.1 m 格，取每個有點格的平均離地高度，乘 0.01 m² 後累加；同格所有來源點等權參與 |
| 三角網格 | 對 XY 建立 Delaunay 三角化，以每片投影面積乘平均頂點高度後累加；預設排除 XY 邊長超過 0.5 m 的三角面 |

無點格不會在體積步驟自動填高，長邊三角面也不會自動補齊，因此兩種算法的覆蓋範圍可能不同。詳細資訊中的「僅實測積分」是獨立用實測點重算的結果，不能直接視為主體積中的可相加分量。

地面偏差、ROI 切割、殘留物件與缺測面形狀都會影響體積。兩種積分結果接近，表示在目前點雲上的計算較一致，仍需檢查底面與重建是否合理。補償不足或失敗時，介面會保留可用資料並列出原因；此時顯示的體積應連同剩餘缺測範圍解讀。模型高度範圍代表形狀假說的敏感度，並非經校準的統計信賴區間。

## 常用參數與對照

以下為部分常用選項，完整列表請執行 `--check --help`。參數由啟動命令列設定。

| 選項 | 預設值 | 用途 |
|---|---|---|
| `--noise-radius` | 0.2 m | 原始點半徑去雜點搜尋距離 |
| `--noise-min-neighbors` | 4 | 半徑內至少需要的其他點數 |
| `--no-neighbor-separation` | 不設定 | 停用以高核心競爭及實測低谷進行的鄰堆分隔 |
| `--roi-core-radius` | 3 m | ROI 核心篩選半徑；預設可依小料堆支撐自動縮小 |
| `--fill-spacing` | 0.25 m | 粗補償 XY 格距，允許 0.15～1 m |
| `--fill-max-distance` | 20 m | 補償距實測的格網路徑距離上限，允許 1～40 m |
| `--fill-tension` | 0.5 | 料面平直化強度，允許 0～2；0 停用新增張力及截面平直化限制 |
| `--fill-sections` | 0.5 | 截面平直化強度，允許 0～1；0 保留張力曲面、不加截面平直化 |
| `--repose-angle` | 0（自動估計） | 從實測自由側坡估計參考角，或指定 5～65°；作柔性側坡上限 |
| `--wall-max-gap` | 80 m | 推估牆端點最大補接路徑長度，轉折時以兩段總長檢查，允許 1～150 m |

例如，檢查單份掃描的僅實測結果，或對照停用側坡限制後的平直料面：

```bash
# 停用全部料面補償，其餘前處理保持啟用
./build/pointcloud_compare --check --no-completion validdata/20261030_CokeStockpile_3_5cm.ply

# 保留平直化與補洞，僅停用安息角側坡上限
./build/pointcloud_compare --check --no-repose validdata/20261030_CokeStockpile_3_5cm.ply
```

另有 `--no-denoise`、`--no-walls`、`--no-wall-links`、`--no-object-filter` 及各補洞步驟的停用選項，適合定位差異來源；關閉前置步驟可能使依賴它的後續步驟無法執行。角度限制不會強迫較平料面達到安息角，也不以頂部脊線取代平頂。

## 專案結構

```text
src/             處理函式庫、Qt／OpenGL 介面與 *_test.cpp 合成測試
  cloud.*        資料結構、PLY 讀取與流程串接
  roi.*          料堆範圍與小料堆邊界恢復
  completion.*   粗補償、平直化與後續補洞串接
  main.cpp       桌面介面與 --check 命令列入口
docs/            完整處理流程、專項方法與歷史驗證記錄
validdata/       自行提供的原始驗證掃描，不納入版控
build/           編譯、測試及產生的文件，不納入版控
CMakeLists.txt   建置與測試設定
Doxyfile         Doxygen 程式參考文件設定
AGENTS.md        專案協作與修改原則
```

## 文件

| 內容 | 文件 |
|---|---|
| **完整處理流程：總覽、逐步算法、參數、限制與測試方式** | **[pipeline.md](docs/pipeline.md)** |
| 密集掃描、體素小群與局部表面去雜點 | [denoise.md](docs/denoise.md) |
| 小料堆通用邊界：粗核心與逐點恢復 | [small_pile_roi.md](docs/small_pile_roi.md) |
| 小料堆 ROI 核心尺度與修正歷程 | [roi_scale.md](docs/roi_scale.md) |
| 靠牆料面恢復與殘牆精修 | [wall_contact.md](docs/wall_contact.md) |
| 未掃到牆段的端點補接 | [wall_links.md](docs/wall_links.md) |
| 工程車／剛性物件排除 | [objects.md](docs/objects.md) |
| 大範圍與稀疏側料面補償 | [sparse_completion.md](docs/sparse_completion.md) |
| 整體形狀與殘差曲面補償 | [completion.md](docs/completion.md) |
| 平頂與實測安息角側坡上限並行 | [repose_reconstruction.md](docs/repose_reconstruction.md) |
| 模型料面／缺測截面平直化、強度與前後比對 | [flatter_completion.md](docs/flatter_completion.md) |
| 小缺口／封閉大缺口／靠牆接縫 | [small_gaps.md](docs/small_gaps.md)、[large_gaps.md](docs/large_gaps.md)、[wall_seams.md](docs/wall_seams.md) |
| 體積算法與現行驗證數值 | [volume.md](docs/volume.md) |
| after_dump 與 14.6 m³ 現場參考值的差異檢查 | [volume_audit.md](docs/volume_audit.md) |
| 原 README 的歷史驗證表格 | [validation_history.md](docs/validation_history.md) |

真實視窗的載入／關閉回歸驗證方式，見完整流程文件中的「失敗與驗證的解讀」。

## 程式參考文件

所有自有 C++ 原始碼、內部輔助函數、介面回呼與測試均附以中文為主的中英 Doxygen 風格註解，說明功能、輸入、輸出與副作用。公開函數的完整契約以標頭宣告為準；`@param[in,out]` 表示原地更新，`void` 函數以「輸出與副作用」說明結果，未使用 `@return`。

安裝 Doxygen 後，在專案根目錄執行：

```bash
doxygen Doxyfile
```

開啟 `build/doxygen/html/index.html` 閱讀參考文件，或查看 `build/doxygen/xml/` 的結構化資料；產物皆在不提交的 `build/`。設定見 [Doxyfile](Doxyfile)。實作及 Lambda 的詳細註解保留於原始碼頁面，避免 Doxygen 將區域參數誤歸到外層函數。
