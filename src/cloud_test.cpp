/**
 * @file cloud_test.cpp
 * @brief 合成回歸測試：點雲資料結構、PLY 讀取及完整流程串接。 / Cloud data, PLY loading and pipeline orchestration. Test fixtures and assertions.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#include "cloud.h"
#include "roi.h"
#include "walls.h"
#include <QTemporaryDir>
#include <QFile>
#include <QtEndian>
#include <cmath>
#include <cstring>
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
 * @brief 執行 cloud 模組的合成回歸測試，失敗時印出原因。 / Run synthetic regression checks for cloud, printing the failure reason.
 * @par 輸入 / Input
 * 無顯式參數；成員函數讀取目前物件狀態。 / No explicit parameters; methods use current object state.
 * @return 0 表示全部斷言通過；1 表示捕捉到測試失敗。 / Zero if all assertions pass; one for a caught test failure.
 */
int main(){try {
    auto out=voxelDownsample({{.01f,.01f,.01f,2},{.09f,.09f,.09f,4},{-.01f,0,0},{-.09f,0,0},{.11f,0,0},{NAN,0,0}});
    require(out.size()==3,"positive/negative voxel separation");
    require(std::abs(out[0].x-.05f)<1e-6&&out[0].intensity==3,"centroid and intensity average");
    require(std::abs(out[1].x+.05f)<1e-6&&std::isnan(out[1].intensity),"negative floor and missing intensity");
    require(voxelDownsample({}).empty(),"empty cloud");
    std::vector<Point> surface;
    for(float offset:{-2.f,2.f})for(int x=0;x<5;++x)for(int y=0;y<5;++y)
        surface.push_back({offset+x*.05f,y*.05f,0,7});
    surface.push_back({0,0,3});surface.push_back({0.01f,0,3});
    require(removeRadiusOutliers(surface)==2,"remove tiny detached pair, retain both real surfaces");
    require(surface.size()==50&&surface.front().intensity==7,"preserve surviving measurements");
    std::vector<Point> boundary{{-.01f,0,0},{.01f,0,0},{0,.01f,0}};
    require(removeRadiusOutliers(boundary,{true,.03,2})==0,"neighbors across negative cell boundary");
    std::vector<Point> isolated{{0,0,0}};
    require(removeRadiusOutliers(isolated,{true,.2,1})==1,"exclude self and allow empty output");
    std::vector<Point> simultaneous{{0,0,0},{.1f,0,0},{.2f,0,0}};
    require(removeRadiusOutliers(simultaneous,{true,.15,2})==2&&simultaneous.size()==1,"simultaneous non-cascading decisions");
    std::vector<Point> terrain;
    for(int x=0;x<15;++x)for(int y=0;y<15;++y)for(int j=0;j<8;++j) {
        float px=x+.1f+j*.02f,py=y+.15f+j*.01f;
        terrain.push_back({px,py,float(.08*px-.04*py-3),9});
        terrain.push_back({px,py,float(.08*px-.04*py+2),5});
    }
    terrain.push_back({100,100,-100});
    auto ground=estimateGround(terrain);
    require(ground.valid&&std::abs(ground.a-.08)<1e-5&&std::abs(ground.b+.04)<1e-5&&std::abs(ground.c+3)<1e-5,"tilted ground wins over upper plane and low outlier");
    std::vector<Point> onGround{{2,4,float(.08*2-.04*4-3),9},{4,7,float(.08*4-.04*7-3),9}};
    double dx=onGround[0].x-onGround[1].x,dy=onGround[0].y-onGround[1].y,dz=onGround[0].z-onGround[1].z;
    double distance=std::sqrt(dx*dx+dy*dy+dz*dz);
    normalizeGround(onGround,ground);
    require(std::abs(onGround[0].z)<1e-5&&std::abs(onGround[1].z)<1e-5,"tilted ground mapped to zero");
    dx=onGround[0].x-onGround[1].x;dy=onGround[0].y-onGround[1].y;dz=onGround[0].z-onGround[1].z;
    require(std::abs(std::sqrt(dx*dx+dy*dy+dz*dz)-distance)<1e-5&&onGround[0].intensity==9,"rigid normalization preserves distance and intensity");
    require(!estimateGround({}).valid,"empty ground rejected");
    std::vector<Point> line;
    for(int x=0;x<50;++x)for(int j=0;j<6;++j)line.push_back({x+j*.01f,0,0});
    require(!estimateGround(line).valid,"collinear ground rejected");
    QTemporaryDir dir;require(dir.isValid(),"temporary directory");
    const QString pipelinePath=dir.filePath("pipeline.ply");
    QFile pipeline(pipelinePath);require(pipeline.open(QIODevice::WriteOnly),"open pipeline fixture");
    pipeline.write("ply\nformat ascii 1.0\nelement vertex 27\nproperty float x\nproperty float y\nproperty float z\nend_header\n");
    for(int x=0;x<5;++x)for(int y=0;y<5;++y)
        pipeline.write((QString::number(x*.05)+" "+QString::number(y*.05)+" 0\n").toUtf8());
    pipeline.write("10 0 0\n10.01 0 0\n");pipeline.close();
    auto filtered=processCloud(pipelinePath,0);
    require(filtered.error.isEmpty()&&filtered.originalCount==27&&filtered.noiseRemoved==2&&filtered.denoisedCount==25,"default pipeline denoises before voxelization");
    require(filtered.before.size()==27&&filtered.after.size()==filtered.reducedCount,"before preview retains rejected noise");
    for(const auto& p:filtered.after)require(p.x<1,"rejected noise absent from processed preview");
    const QString roiPath=dir.filePath("roi_pipeline.ply");
    std::vector<Point> scene;
    for(int x=-20;x<40;++x)for(int y=-20;y<40;++y)for(int j=0;j<4;++j) {
        const bool pile=x>=0&&x<20&&y>=0&&y<20;
        if(pile&&x>=8&&x<12&&y>=8&&y<12)continue;
        scene.push_back({float(x*.5+.1+(j%2)*.15),float(y*.5+.1+(j/2)*.15),pile?2.f:0.f});
    }
    QFile roiFile(roiPath);require(roiFile.open(QIODevice::WriteOnly),"open ROI integration fixture");
    roiFile.write((QString("ply\nformat ascii 1.0\nelement vertex %1\nproperty float x\nproperty float y\nproperty float z\nend_header\n").arg(qulonglong(scene.size()))).toUtf8());
    for(const auto& p:scene)roiFile.write((QString::number(p.x)+" "+QString::number(p.y)+" "+QString::number(p.z)+"\n").toUtf8());
    roiFile.close();
    RoiOptions roiSettings;roiSettings.coreRadius=.5;roiSettings.bridgeDistance=0;roiSettings.margin=0;
    auto all=processCloud(roiPath,0,{false,.2,4},true,&roiSettings);
    auto limited=processCloud(roiPath,1,{false,.2,4},true,&roiSettings);
    require(all.ground.valid&&all.roi&&all.roi->valid&&all.roi->contains(5,5),"pipeline normalizes ground and encloses pile hole");
    require(all.after.size()==all.roi->pointCount&&all.roi->pointCount<all.reducedCount&&all.before.size()==scene.size(),"ROI filters right pane only");
    require(limited.roi->valid&&limited.roi->area==all.roi->area&&limited.roi->pointCount==all.roi->pointCount&&limited.after.size()==1,"ROI independent of display cap");
    auto unaligned=processCloud(roiPath,1,{false,.2,4},false,&roiSettings);
    require(unaligned.walls&&!unaligned.walls->attempted&&unaligned.walls->removedCount==0&&unaligned.roi&&!unaligned.roi->valid&&unaligned.after.size()==1,"no ground leaves original result available");
    for(int format=0;format<3;++format){
        QString path=dir.filePath(QString::number(format)+".ply");QFile f(path);require(f.open(QIODevice::WriteOnly),"open fixture");
        QByteArray header="ply\nformat ";header+=format==0?"ascii":format==1?"binary_little_endian":"binary_big_endian";
        header+=" 1.0\nelement vertex 3\nproperty float z\nproperty uchar red\nproperty float x\nproperty float y\nend_header\n";f.write(header);
        if(!format)f.write("0.01 255 0.01 0.01\n0.09 0 0.09 0.09\n0 0 -0.01 0\n");
        else for(const auto& p:std::vector<Point>{{.01f,.01f,.01f},{.09f,.09f,.09f},{-.01f,0,0}}){
            /**
             * @cond LOCAL_CALLBACKS
             * @brief 依測試指定端序寫入一個 float32。 / Write one float32 in the test-selected byte order.
             * @param[in] value 要寫出的浮點值。 / Floating-point value to write.
             * @par 輸入與捕獲 / Input and captures
             * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
             * @par 輸出與副作用 / Output and effects
             * 無回傳值；依上述功能更新捕獲的容器、狀態或繪圖輸出。 / No return value; updates captured containers, state or rendering as described above.
             * @endcond
             */
            auto writeFloat=[&](float value){quint32 bits;std::memcpy(&bits,&value,4);char bytes[4];if(format==1)qToLittleEndian(bits,bytes);else qToBigEndian(bits,bytes);f.write(bytes,4);};
            writeFloat(p.z);f.write("\0",1);writeFloat(p.x);writeFloat(p.y);
        }
        f.close();auto c=processCloud(path,1,{false,.2,4});require(c.error.isEmpty(),"PLY decoding");require(c.originalCount==3&&c.reducedCount==2,"full computation independent of display cap");require(c.before.size()==1&&c.after.size()==1,"preview cap");
        QFile truncated(path);require(truncated.open(QIODevice::WriteOnly|QIODevice::Truncate),"truncate fixture");truncated.write(header);truncated.close();require(!processCloud(path).error.isEmpty(),"truncated input rejected");
    }
    std::cout<<"Voxel geometry, intensity, PLY formats, truncation and preview independence passed\n";
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
