/**
 * @file ply_export_test.cpp
 * @brief 合成回歸測試：完整處理點雲 XYZ／強度的原子 PLY 匯出。 / Atomic PLY export of full processed XYZ/intensity data. Test fixtures and assertions.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#include "ply_export.h"
#include "completion.h"
#include "roi.h"
#include "walls.h"
#include <QTemporaryDir>
#include <QFile>
#include <QDataStream>
#include <cmath>
#include <iostream>
#include <stdexcept>
/**
 * @brief 驗證測試條件，失敗時以訊息拋出例外。 / Assert a test condition and throw with its message on failure.
 * @param[in] ok 斷言必須成立的條件。 / Condition that must hold.
 * @param[in] message 斷言失敗時的訊息。 / Message used on assertion failure.
 * @par 輸出與副作用 / Output and effects
 * 條件不成立時拋出 std::runtime_error；成功時無回傳值。 / Throws std::runtime_error on failure; otherwise no return value.
 */
static void require(bool ok,const char* message){if(!ok)throw std::runtime_error(message);}
/**
 * @brief 執行 ply_export 模組的合成回歸測試，失敗時印出原因。 / Run synthetic regression checks for ply_export, printing the failure reason.
 * @par 輸入 / Input
 * 無顯式參數；成員函數讀取目前物件狀態。 / No explicit parameters; methods use current object state.
 * @return 0 表示全部斷言通過；1 表示捕捉到測試失敗。 / Zero if all assertions pass; one for a caught test failure.
 */
int main(){try {
    QTemporaryDir dir;require(dir.isValid(),"temporary directory");
    const QString source=dir.filePath("source.ply");QFile input(source);require(input.open(QIODevice::WriteOnly),"fixture");
    input.write("ply\nformat ascii 1.0\nelement vertex 3\nproperty float x\nproperty float y\nproperty float z\nproperty float scalar_intensity\nend_header\n0.02 0.02 1 10\n0.12 0.02 2 20\n0.22 0.02 3 30\n");input.close();
    RoiOptions roi;roi.enabled=false;WallOptions walls;walls.enabled=false;CompletionOptions fill;fill.enabled=false;DenoiseOptions denoise;denoise.enabled=false;
    auto c=processCloud(source,1,denoise,false,&roi,&walls,&fill);
    require(c.error.isEmpty()&&c.after.size()==1&&c.processed.size()==3,"full export measurements independent of display limit");
    require(c.processed[0].intensity==10&&c.processed[2].intensity==30,"read CloudCompare scalar_intensity");
    c.completion=std::make_shared<CompletionResult>();c.completion->valid=true;
    c.completion->local.push_back({.32f,.02f,4});c.completion->model.push_back({.42f,.02f,5});
    const QString output=dir.filePath(QString::fromUtf8("匯出.ply"));require(exportProcessedPly(output,c)==5,"include full completion independent of display vectors");
    QFile file(output);require(file.open(QIODevice::ReadOnly),"read exported file");QByteArray header,line;
    do {line=file.readLine();header+=line;}while(!line.isEmpty()&&line!="end_header\n");
    require(header.contains("format binary_little_endian 1.0")&&header.contains("element vertex 5\n")&&header.contains("property float intensity\n"),"PLY schema and count");
    QDataStream stream(&file);stream.setByteOrder(QDataStream::LittleEndian);stream.setFloatingPointPrecision(QDataStream::SinglePrecision);
    for(int i=0;i<5;++i){float x,y,z,intensity;stream>>x>>y>>z>>intensity;require(std::abs(x-(.02f+i*.1f))<1e-6&&y==.02f&&z==i+1,"XYZ payload roundtrip");require(i<3?intensity==(i+1)*10:std::isnan(intensity),"measured intensity and unknown synthetic intensity");}
    require(stream.status()==QDataStream::Ok&&file.atEnd(),"exact four float32 fields per vertex");file.close();
    auto roundtrip=processCloud(output,0,denoise,false,&roi,&walls,&fill);require(roundtrip.error.isEmpty()&&roundtrip.originalCount==5,"exported PLY readable by pipeline");
    auto invalid=c;invalid.processed[0].z=NAN;bool failed=false;try{exportProcessedPly(output,invalid);}catch(const std::runtime_error&){failed=true;}
    require(failed,"reject invalid geometry");require(file.open(QIODevice::ReadOnly)&&file.readAll().startsWith(header),"failed export preserves existing target");file.close();
    bool badPath=false;try{exportProcessedPly(dir.filePath("missing/path.ply"),c);}catch(const std::runtime_error&){badPath=true;}require(badPath,"report write failures");
    bool empty=false;try{exportProcessedPly(dir.filePath("empty.ply"),Cloud{});}catch(const std::runtime_error&){empty=true;}require(empty,"reject empty export");
    std::cout<<"Full processed PLY: intensity, completion, binary roundtrip, atomic errors passed\n";
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
