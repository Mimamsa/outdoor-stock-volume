/**
 * @file main.cpp
 * @brief 命令列、Qt 非同步介面及左右 OpenGL 視覺化。 / CLI, asynchronous Qt UI and side-by-side OpenGL visualization.
 * @details 中文為主，英文對照；除另註外，座標與長度皆為公尺。
 * Chinese-first bilingual documentation; coordinates and lengths are in meters unless stated otherwise.
 */
#include "cloud.h"
#include "roi.h"
#include "objects.h"
#include "walls.h"
#include "completion.h"
#include "volume.h"
#include "ply_export.h"
#include <QMessageBox>
#include <QInputDialog>
#include <QSaveFile>
#include <QImage>
#include <iomanip>
#include <QCheckBox>
#include <QComboBox>
#include <QApplication>
#include <QCommandLineParser>
#include <QDir>
#include <QFileDialog>
#include <QFutureWatcher>
#include <QLabel>
#include <QPlainTextEdit>
#include <QToolButton>
#include <QMatrix4x4>
#include <QMouseEvent>
#include <QOpenGLBuffer>
#include <QOpenGLFunctions_3_3_Core>
#include <QOpenGLShaderProgram>
#include <QOpenGLVertexArrayObject>
#include <QOpenGLWidget>
#include <QPainter>
#include <QPushButton>
#include <QSurfaceFormat>
#include <QTimer>
#include <QVBoxLayout>
#include <QWheelEvent>
#include <QtConcurrent>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>

/** @brief 共用相機的左右 GPU 點雲顯示；事件驅動重繪。 / Shared-camera GPU panes; event-driven repaint. */
class Viewer:public QOpenGLWidget,protected QOpenGLFunctions_3_3_Core {
    QOpenGLShaderProgram shader;
    QOpenGLVertexArrayObject vao;
    QOpenGLBuffer buffers[4];
    std::shared_ptr<Cloud> cloud;
    int counts[4]{};
    bool showLocal=true,showModel=true,photoMode=false,pileOnly=false;
    bool ready=false,dirty=false,resourcesLive=false;
    QMetaObject::Connection contextCleanupConnection;
    QString error;
    QVector3D center;
    float radius=1,zoom=1,yaw=-35,pitch=-55,panX=0,panY=0;
    QPoint last;
    QMatrix4x4 paneMatrices[2];
    /** @brief 在有效 context 中釋放一次 GL 資源；可安全重複呼叫。
     * Release GL resources once with the context current; repeated calls are harmless.
     * @par 輸入 / Input
     * 無顯式參數；成員函數讀取目前物件狀態。 / No explicit parameters; methods use current object state.
     * @par 輸出與副作用 / Output and effects
     * 無回傳值；輸出為上述原地資料更新或物件／繪圖狀態變更。 / No return value; output is the in-place data or object/rendering state update described above.
     */
    void cleanup() {
        ready=false;
        if(!resourcesLive||!context()) return;
        makeCurrent();
        for(auto& b:buffers) b.destroy();
        vao.destroy(); shader.removeAllShaders();
        resourcesLive=false;
        doneCurrent();
    }
    /**
     * @brief 初始化 OpenGL、著色器、緩衝及 context 清理連線。 / Initialize OpenGL, shaders, buffers and context cleanup connection.
     * @par 頂點著色器 main：輸入／輸出 / Vertex shader main: input/output
     * 輸入 p（位置）、mvp（投影矩陣）、lo/hi（高度色階）、layer（圖層）。
     * 輸出 gl_Position、gl_PointSize 與 color；不修改 CPU 點雲。
     * Inputs are position p, matrix mvp, height limits lo/hi and layer; outputs are
     * gl_Position, gl_PointSize and interpolated color, without changing CPU points.
     * @par 片段著色器 main：輸入／輸出 / Fragment shader main: input/output
     * 讀取插值 color，輸出不透明 frag RGBA。 / Read interpolated color and emit opaque frag RGBA.
     * @par 輸入 / Input
     * 無顯式參數；成員函數讀取目前物件狀態。 / No explicit parameters; methods use current object state.
     * @par 輸出與副作用 / Output and effects
     * 無回傳值；輸出為上述原地資料更新或物件／繪圖狀態變更。 / No return value; output is the in-place data or object/rendering state update described above.
     */
    void initializeGL() override {
        if(!initializeOpenGLFunctions()) {error="需要 OpenGL 3.3";return;}
        QObject::disconnect(contextCleanupConnection);
        contextCleanupConnection=connect(context(),&QOpenGLContext::aboutToBeDestroyed,this,
        /**
         * @cond LOCAL_CALLBACKS
         * @brief 在 context 銷毀前釋放 OpenGL 資源。 / Release OpenGL resources before context destruction.
         * @par 輸入與捕獲 / Input and captures
         * 無顯式參數；捕獲值提供目前函數作用域的設定與狀態。 / No explicit parameters; captures provide settings and state from the enclosing scope.
         * @par 輸出與副作用 / Output and effects
         * 無回傳值；依上述功能更新捕獲的容器、狀態或繪圖輸出。 / No return value; updates captured containers, state or rendering as described above.
         * @endcond
         */
        [this]{cleanup();},Qt::DirectConnection);
        resourcesLive=true;
        ready=shader.addShaderFromSourceCode(QOpenGLShader::Vertex,
            "#version 330 core\nlayout(location=0) in vec3 p; uniform mat4 mvp; uniform float lo; uniform float hi; uniform int layer; out vec3 color;"
            "void main(){gl_Position=mvp*vec4(p,1);gl_PointSize=2.;float t=hi>lo?clamp((p.z-lo)/(hi-lo),0.,1.):.5;"
            "color=layer==2?vec3(.1,.95,.9):layer==3?vec3(1.,.6,.08):mix(vec3(.15,.45,1.),vec3(1.,.55,.15),t);}")
            &&shader.addShaderFromSourceCode(QOpenGLShader::Fragment,
            "#version 330 core\nin vec3 color;out vec4 frag;void main(){frag=vec4(color,1);}")&&shader.link();
        error=shader.log(); vao.create(); for(auto& b:buffers)b.create(); dirty=true;
    }
    /**
     * @brief 繪製同步相機的前後點雲與可見覆蓋圖層。 / Render synchronized before/after clouds and enabled overlays.
     * @par 輸入 / Input
     * 無顯式參數；成員函數讀取目前物件狀態。 / No explicit parameters; methods use current object state.
     * @par 輸出與副作用 / Output and effects
     * 無回傳值；輸出為上述原地資料更新或物件／繪圖狀態變更。 / No return value; output is the in-place data or object/rendering state update described above.
     */
    void paintGL() override {
        if(!ready) {QPainter p(this);p.fillRect(rect(),Qt::black);p.setPen(Qt::white);p.drawText(rect(),Qt::AlignCenter,error);return;}
        glDisable(GL_SCISSOR_TEST);glEnable(GL_DEPTH_TEST);glEnable(GL_PROGRAM_POINT_SIZE);
        glClearColor(.045,.055,.075,1);glClear(GL_COLOR_BUFFER_BIT|GL_DEPTH_BUFFER_BIT);
        vao.bind();shader.bind();
        if(cloud&&dirty) {
            const std::vector<Point>* samples[]{&cloud->before,&cloud->after,&cloud->localFill,&cloud->modelFill};
            for(int i=0;i<4;++i){buffers[i].bind();buffers[i].allocate(samples[i]->data(),int(samples[i]->size()*sizeof(Point)));counts[i]=int(samples[i]->size());}
            dirty=false;
        }
        for(int i=0;i<2;++i) {
            int left=i?width()/2:0,w=i?width()-left:width()/2;
            float dpr=devicePixelRatioF();glViewport(int(left*dpr),0,int(w*dpr),int(height()*dpr));
            QMatrix4x4 projection,view;float e=radius*zoom,aspect=float(w)/std::max(1,height());
            projection.ortho(-e*aspect,e*aspect,-e,e,-radius*10,radius*10);
            view.translate(panX,panY,0);view.rotate(pitch,1,0,0);view.rotate(yaw,0,0,1);view.translate(-center);
            paneMatrices[i]=projection*view;shader.setUniformValue("mvp",paneMatrices[i]);shader.setUniformValue("lo",cloud?cloud->zMin:0);shader.setUniformValue("hi",cloud?cloud->zMax:1);
            for(int layer=0;layer<4;++layer) {
                if((i==0&&layer!=0)||(i==1&&layer==0)||(layer==2&&!showLocal)||(layer==3&&!showModel))continue;
                shader.setUniformValue("layer",layer);
                const int buffer=layer;
                buffers[buffer].bind();glEnableVertexAttribArray(0);glVertexAttribPointer(0,3,GL_FLOAT,GL_FALSE,sizeof(Point),nullptr);
                glDrawArrays(GL_POINTS,0,counts[buffer]);glDisableVertexAttribArray(0);buffers[buffer].release();
            }
        }
        shader.release();vao.release();
        QPainter p(this);p.setPen(QColor(90,100,115));p.drawLine(width()/2,0,width()/2,height());
        p.setPen(Qt::white);
        if(!photoMode) {
            p.drawText(16,26,"處理前");
            p.drawText(width()/2+16,26,"處理後");
        }
        if(cloud&&cloud->ground.valid) {
            for(int pane=0;pane<2;++pane) {
                int left=pane?width()/2:0,w=pane?width()-left:width()/2;
                p.save();p.setClipRect(left,50,w,height()-50);p.setPen(QPen(QColor(80,210,170,130),1,Qt::DashLine));
                /**
                 * @cond LOCAL_CALLBACKS
                 * @brief 使用目前窗格矩陣將世界座標投影至 Qt 像素位置。 / Project world coordinates to Qt pixels with the current pane matrix.
                 * @param[in] x X 座標（m）。 / X coordinate (m).
                 * @param[in] y Y 座標（m）。 / Y coordinate (m).
                 * @par 輸入與捕獲 / Input and captures
                 * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
                 * @return 窗格中的二維像素座標。 / Two-dimensional pixel coordinates in the pane.
                 * @endcond
                 */
                auto project=[&](float x,float y){auto q=paneMatrices[pane].map(QVector3D(x,y,0));return QPointF(left+(q.x()+1)*w/2,(1-q.y())*height()/2);};
                // 取景中心附近有限 10 m 網格；顯示輔助，不參與處理。
                // Bounded 10 m reference grid near scene center; visualization only.
                float cx=std::floor(center.x()/10)*10,cy=std::floor(center.y()/10)*10;
                for(int j=-10;j<=10;++j){p.drawLine(project(cx+j*10,cy-100),project(cx+j*10,cy+100));p.drawLine(project(cx-100,cy+j*10),project(cx+100,cy+j*10));}
                p.restore();
            }
            p.setPen(Qt::white);
        }
        if(!pileOnly&&cloud&&cloud->roi&&cloud->roi->valid) {
            for(int pane=0;pane<2;++pane) {
                int left=pane?width()/2:0,w=pane?width()-left:width()/2;
                p.save();p.setClipRect(left,50,w,height()-50);p.setPen(QPen(QColor(255,215,65),2));
                /**
                 * @cond LOCAL_CALLBACKS
                 * @brief 使用目前窗格矩陣將世界座標投影至 Qt 像素位置。 / Project world coordinates to Qt pixels with the current pane matrix.
                 * @param[in] x X 座標（m）。 / X coordinate (m).
                 * @param[in] y Y 座標（m）。 / Y coordinate (m).
                 * @par 輸入與捕獲 / Input and captures
                 * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
                 * @return 窗格中的二維像素座標。 / Two-dimensional pixel coordinates in the pane.
                 * @endcond
                 */
                auto project=[&](float x,float y){auto q=paneMatrices[pane].map(QVector3D(x,y,.03f));return QPointF(left+(q.x()+1)*w/2,(1-q.y())*height()/2);};
                for(const auto& edge:cloud->roi->boundary)p.drawLine(project(edge[0],edge[1]),project(edge[2],edge[3]));
                p.restore();
                p.setPen(QColor(255,215,65));
            }
        }
        if(!pileOnly&&cloud&&cloud->walls&&!cloud->walls->strips.empty()) {
            p.save();p.setClipRect(0,50,width()/2,height()-50);p.setPen(QPen(QColor(255,90,215),1));
            /**
             * @cond LOCAL_CALLBACKS
             * @brief 使用目前窗格矩陣將世界座標投影至 Qt 像素位置。 / Project world coordinates to Qt pixels with the current pane matrix.
             * @param[in] x X 座標（m）。 / X coordinate (m).
             * @param[in] y Y 座標（m）。 / Y coordinate (m).
             * @param[in] z 高度或格網高度陣列（m），依型別區分。 / Height or grid-height array (m), as indicated by type.
             * @par 輸入與捕獲 / Input and captures
             * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
             * @return 窗格中的二維像素座標。 / Two-dimensional pixel coordinates in the pane.
             * @endcond
             */
            auto project=[&](float x,float y,float z){auto q=paneMatrices[0].map(QVector3D(x,y,z));return QPointF((q.x()+1)*(width()/2)/2,(1-q.y())*height()/2);};
            for(const auto& e:cloud->walls->outlines)p.drawLine(project(e[0],e[1],e[2]),project(e[3],e[4],e[5]));
            p.restore();
        }
        if(!pileOnly&&cloud&&cloud->walls&&cloud->walls->inferredCount) {
            for(int pane=0;pane<2;++pane) {
                int left=pane?width()/2:0,w=pane?width()-left:width()/2;
                p.save();p.setClipRect(left,50,w,height()-50);p.setPen(QPen(QColor(255,90,90),2,Qt::DashLine));
                /**
                 * @cond LOCAL_CALLBACKS
                 * @brief 使用目前窗格矩陣將世界座標投影至 Qt 像素位置。 / Project world coordinates to Qt pixels with the current pane matrix.
                 * @param[in] x X 座標（m）。 / X coordinate (m).
                 * @param[in] y Y 座標（m）。 / Y coordinate (m).
                 * @param[in] z 高度或格網高度陣列（m），依型別區分。 / Height or grid-height array (m), as indicated by type.
                 * @par 輸入與捕獲 / Input and captures
                 * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
                 * @return 窗格中的二維像素座標。 / Two-dimensional pixel coordinates in the pane.
                 * @endcond
                 */
                auto project=[&](float x,float y,float z){auto q=paneMatrices[pane].map(QVector3D(x,y,z));return QPointF(left+(q.x()+1)*w/2,(1-q.y())*height()/2);};
                for(const auto& e:cloud->walls->inferredOutlines)p.drawLine(project(e[0],e[1],e[2]),project(e[3],e[4],e[5]));
                p.restore();
            }
        }
        if(!pileOnly&&cloud&&cloud->roi&&cloud->roi->objects&&!cloud->roi->objects->candidates.empty()) {
            const auto& objects=*cloud->roi->objects;
            for(int pane=0;pane<2;++pane) {
                int left=pane?width()/2:0,w=pane?width()-left:width()/2;
                p.save();p.setClipRect(left,50,w,height()-50);p.setPen(QPen(QColor(80,255,130),2,Qt::DashLine));
                /**
                 * @cond LOCAL_CALLBACKS
                 * @brief 使用目前窗格矩陣將世界座標投影至 Qt 像素位置。 / Project world coordinates to Qt pixels with the current pane matrix.
                 * @param[in] x X 座標（m）。 / X coordinate (m).
                 * @param[in] y Y 座標（m）。 / Y coordinate (m).
                 * @param[in] z 高度或格網高度陣列（m），依型別區分。 / Height or grid-height array (m), as indicated by type.
                 * @par 輸入與捕獲 / Input and captures
                 * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
                 * @return 窗格中的二維像素座標。 / Two-dimensional pixel coordinates in the pane.
                 * @endcond
                 */
                auto project=[&](float x,float y,float z){auto q=paneMatrices[pane].map(QVector3D(x,y,z));return QPointF(left+(q.x()+1)*w/2,(1-q.y())*height()/2);};
                for(const auto& e:objects.outlines)p.drawLine(project(e[0],e[1],e[2]),project(e[3],e[4],e[5]));
                p.restore();
            }
        }
        if(!pileOnly&&cloud&&cloud->completion) {
            const auto& fill=*cloud->completion;
            if(fill.valid) {
                for(int pane=0;pane<2;++pane) {
                    int left=pane?width()/2:0,w=pane?width()-left:width()/2;
                    p.save();p.setClipRect(left,50,w,height()-50);p.setPen(QPen(QColor(190,225,255),1,Qt::DashLine));
                    /**
                     * @cond LOCAL_CALLBACKS
                     * @brief 使用目前窗格矩陣將世界座標投影至 Qt 像素位置。 / Project world coordinates to Qt pixels with the current pane matrix.
                     * @param[in] x X 座標（m）。 / X coordinate (m).
                     * @param[in] y Y 座標（m）。 / Y coordinate (m).
                     * @par 輸入與捕獲 / Input and captures
                     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
                     * @return 窗格中的二維像素座標。 / Two-dimensional pixel coordinates in the pane.
                     * @endcond
                     */
                    auto project=[&](float x,float y){auto q=paneMatrices[pane].map(QVector3D(x,y,.05f));return QPointF(left+(q.x()+1)*w/2,(1-q.y())*height()/2);};
                    for(const auto& e:fill.boundary)p.drawLine(project(e[0],e[1]),project(e[2],e[3]));
                    p.restore();
                }
            }
        }
        if(!photoMode&&!pileOnly)for(int pane=0;pane<2;++pane)drawCoordinateAxes(p,pane);
        if(!photoMode&&!cloud)p.drawText(rect(),Qt::AlignCenter,"開啟 PLY 點雲以比較處理前後");
    }
    /** @brief 在兩側標示實際原點與公尺制軸長，並提供固定位置的方向指示。
     * Draw metric axes at the actual origin plus a fixed-position orientation triad in each pane.
     * Uses the scene's rotation; the corner triad ignores pan/zoom so directions remain visible.
     * @param[in,out] painter 目前窗格的 QPainter，更新筆刷／繪圖狀態並繪製。 / Current painter; drawing state is updated and primitives rendered.
     * @param[in] pane 窗格索引：0 左側、1 右側。 / Pane index: zero left, one right.
     * @par 輸出與副作用 / Output and effects
     * 無回傳值；輸出為上述原地資料更新或物件／繪圖狀態變更。 / No return value; output is the in-place data or object/rendering state update described above.
     */
    void drawCoordinateAxes(QPainter& painter,int pane) const {
        const int left=pane?width()/2:0,w=pane?width()-left:width()/2;
        const QVector3D axes[]{{1,0,0},{0,1,0},{0,0,1}};
        const QColor colors[]{QColor(255,100,100),QColor(100,230,135),QColor(100,170,255)};
        const QString labels[]{"X","Y","Z"};
        painter.save();painter.setClipRect(left,50,w,height()-50);painter.setRenderHint(QPainter::Antialiasing);
        auto font=painter.font();font.setBold(true);painter.setFont(font);
        /**
         * @cond LOCAL_CALLBACKS
         * @brief 繪製方向箭頭、箭翼及文字標籤。 / Draw an orientation arrow, arrowhead and text label.
         * @param[in] start 起始陣列索引或箭頭起點（依型別）。 / Starting array index or arrow start, depending on type.
         * @param[in] end 箭頭終點（像素）。 / Arrow endpoint (pixels).
         * @param[in] color 箭頭與文字顏色。 / Arrow and text color.
         * @param[in] label 方向標籤。 / Direction label.
         * @par 輸入與捕獲 / Input and captures
         * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
         * @par 輸出與副作用 / Output and effects
         * 無回傳值；依上述功能更新捕獲的容器、狀態或繪圖輸出。 / No return value; updates captured containers, state or rendering as described above.
         * @endcond
         */
        auto arrow=[&](QPointF start,QPointF end,const QColor& color,const QString& label) {
            painter.setPen(QPen(color,2));painter.drawLine(start,end);
            QPointF delta=end-start;double length=std::hypot(delta.x(),delta.y());
            if(length>8) {
                QPointF unit=delta/length,normal(-unit.y(),unit.x());
                painter.drawLine(end,end-unit*7+normal*3);painter.drawLine(end,end-unit*7-normal*3);
            }
            painter.drawText(end+QPointF(5,-5),label);
        };
        // 世界軸固定 1 公尺，隨點雲一起平移／縮放。
        // World axes are exactly one meter long and follow scene pan/zoom.
        constexpr float axisLength=1.f;
        /**
         * @cond LOCAL_CALLBACKS
         * @brief 使用目前窗格矩陣將世界座標投影至 Qt 像素位置。 / Project world coordinates to Qt pixels with the current pane matrix.
         * @param[in] point 待投影的三維點（m）。 / Three-dimensional point to project (m).
         * @par 輸入與捕獲 / Input and captures
         * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
         * @return 窗格中的二維像素座標。 / Two-dimensional pixel coordinates in the pane.
         * @endcond
         */
        auto project=[&](const QVector3D& point) {
            auto q=paneMatrices[pane].map(point);
            return QPointF(left+(q.x()+1)*w/2,(1-q.y())*height()/2);
        };
        if(cloud) {
            QPointF origin=project({0,0,0});
            for(int a=0;a<3;++a)arrow(origin,project(axes[a]*axisLength),colors[a],labels[a]);
            painter.setPen(Qt::white);painter.drawText(origin+QPointF(5,17),QString("O (0,0,0) · %1 m").arg(axisLength));
        }
        // 方向圖固定在角落，即使真正原點不在畫面內仍能辨識座標方向。
        // The corner triad stays visible even when the actual origin is outside the viewport.
        QMatrix4x4 rotation;rotation.rotate(pitch,1,0,0);rotation.rotate(yaw,0,0,1);
        QPointF center(left+82,height()-68);
        // 由後往前繪製，使投影重疊時前方座標軸仍清楚。
        // Draw back-to-front for overlapping projected axes.
        int order[]{0,1,2};
        std::sort(order,order+3,
        /**
         * @cond LOCAL_CALLBACKS
         * @brief 依相機深度排序座標軸，控制繪圖遮擋順序。 / Sort coordinate axes by camera depth for drawing order.
         * @param[in] a 比較或判斷用的輸入值，型別見函數簽章。 / Input value for comparison or membership; see signature for type.
         * @param[in] b 比較或判斷用的輸入值，型別見函數簽章。 / Input value for comparison or membership; see signature for type.
         * @par 輸入與捕獲 / Input and captures
         * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
         * @return true 表示第一軸應先繪製。 / True if the first axis should be drawn first.
         * @endcond
         */
        [&](int a,int b){return rotation.mapVector(axes[a]).z()<rotation.mapVector(axes[b]).z();});
        for(int a:order) {
            auto direction=rotation.mapVector(axes[a]);
            arrow(center,center+QPointF(direction.x()*44,-direction.y()*44),colors[a],"+"+labels[a]);
        }
        painter.setPen(Qt::white);painter.setBrush(Qt::white);painter.drawEllipse(center,2,2);
        font.setBold(false);painter.setFont(font);
        painter.drawText(QPointF(left+22,height()-120),cloud&&cloud->ground.valid?"地面歸零座標 · m":"來源座標 · m");
        painter.drawText(QPointF(left+22,height()-22),"X 紅 · Y 綠 · Z 藍");
        painter.restore();
    }
    /**
     * @brief 記錄拖曳起點。 / Record the initial drag position.
     * @param[in] e Qt 傳入的事件，不轉移所有權。 / Qt event, without ownership transfer.
     * @par 輸出與副作用 / Output and effects
     * 無回傳值；輸出為上述原地資料更新或物件／繪圖狀態變更。 / No return value; output is the in-place data or object/rendering state update described above.
     */
    void mousePressEvent(QMouseEvent* e) override {last=e->pos();}
    /**
     * @brief 依滑鼠拖曳更新共用相機旋轉或平移。 / Update shared camera rotation or translation from dragging.
     * @param[in] e Qt 傳入的事件，不轉移所有權。 / Qt event, without ownership transfer.
     * @par 輸出與副作用 / Output and effects
     * 無回傳值；輸出為上述原地資料更新或物件／繪圖狀態變更。 / No return value; output is the in-place data or object/rendering state update described above.
     */
    void mouseMoveEvent(QMouseEvent* e) override {
        QPoint delta=e->pos()-last;last=e->pos();
        if(e->buttons()&Qt::RightButton||(e->buttons()&Qt::LeftButton&&e->modifiers()&Qt::ShiftModifier)) {
            float scale=2*radius*zoom/std::max(1,height());panX+=delta.x()*scale;panY-=delta.y()*scale;
        }else if(e->buttons()&Qt::LeftButton){yaw+=delta.x()*.4f;pitch+=delta.y()*.4f;}
        update();
    }
    /**
     * @brief 依滾輪量更新有界縮放倍率。 / Update bounded zoom from wheel movement.
     * @param[in] e Qt 傳入的事件，不轉移所有權。 / Qt event, without ownership transfer.
     * @par 輸出與副作用 / Output and effects
     * 無回傳值；輸出為上述原地資料更新或物件／繪圖狀態變更。 / No return value; output is the in-place data or object/rendering state update described above.
     */
    void wheelEvent(QWheelEvent* e) override {zoom=std::clamp(zoom*float(std::exp(-e->angleDelta().y()*.001)),.001f,100.f);update();}
    /**
     * @brief 雙擊重設共用相機。 / Reset the shared camera on double click.
     * @par 輸入 / Input
     * Qt 傳入未命名的 QMouseEvent*，本方法不讀取事件內容。 / Qt supplies an unnamed QMouseEvent pointer; its contents are unused.
     * @par 輸出與副作用 / Output and effects
     * 無回傳值；輸出為上述原地資料更新或物件／繪圖狀態變更。 / No return value; output is the in-place data or object/rendering state update described above.
     */
    void mouseDoubleClickEvent(QMouseEvent*) override {reset();}
public:
    /**
     * @brief 建立左右並列視窗元件並設定最小尺寸。 / Construct the side-by-side viewer and set its minimum size.
     * @param[in] parent Qt 父元件；nullptr 表示無父元件。 / Qt parent widget; null means no parent.
     * @par 輸出與副作用 / Output and effects
     * 無回傳值；輸出為上述原地資料更新或物件／繪圖狀態變更。 / No return value; output is the in-place data or object/rendering state update described above.
     */
    explicit Viewer(QWidget* parent=nullptr):QOpenGLWidget(parent) {setMinimumSize(700,400);}
    /**
     * @brief 中斷 context 清理連線並安全釋放 OpenGL 資源。 / Disconnect context cleanup and safely release OpenGL resources.
     * @par 輸入 / Input
     * 無顯式參數；成員函數讀取目前物件狀態。 / No explicit parameters; methods use current object state.
     * @par 輸出與副作用 / Output and effects
     * 無回傳值；輸出為上述原地資料更新或物件／繪圖狀態變更。 / No return value; output is the in-place data or object/rendering state update described above.
     */
    ~Viewer() override {
        // 基底 QOpenGLWidget 解構時才銷毀 context，此時本類別的 GL 成員已不存在。
        // The base destroys its context after our GL members die; disconnect before member destruction.
        QObject::disconnect(contextCleanupConnection);
        cleanup();
    }
    /** @brief 更換樣本並依原始邊界重設取景。 / Replace previews and frame original bounds.
     * @param[in] value 共用的處理結果，保留 shared_ptr 生命週期。 / Shared processing result retained by shared_ptr.
     * @par 輸出與副作用 / Output and effects
     * 無回傳值；輸出為上述原地資料更新或物件／繪圖狀態變更。 / No return value; output is the in-place data or object/rendering state update described above.
     */
    void setCloud(std::shared_ptr<Cloud> value) {
        cloud=std::move(value);
        Point low=cloud->low,high=cloud->high;
        if(cloud->roi&&cloud->roi->valid){low=cloud->roi->low;high=cloud->roi->high;low.z=0;}
        if(cloud->completion&&cloud->completion->valid) {
            const auto& f=*cloud->completion;
            low={std::min(low.x,f.low.x),std::min(low.y,f.low.y),std::min(low.z,f.low.z)};
            high={std::max(high.x,f.high.x),std::max(high.y,f.high.y),std::max(high.z,f.high.z)};
        }
        center=QVector3D((low.x+high.x)/2,(low.y+high.y)/2,(low.z+high.z)/2);
        radius=std::max(.1f,QVector3D(high.x-low.x,high.y-low.y,high.z-low.z).length()*.65f);
        dirty=true;reset();
    }
    /**
     * @brief 切換局部及模型補點顯示，體積與匯出不變。 / Toggle local/model fill visibility without affecting volume or export.
     * @param[in] local 是否顯示局部補點。 / Whether to display local estimates.
     * @param[in] model 是否顯示模型補點。 / Whether to display model estimates.
     * @par 輸出與副作用 / Output and effects
     * 無回傳值；輸出為上述原地資料更新或物件／繪圖狀態變更。 / No return value; output is the in-place data or object/rendering state update described above.
     */
    void setFillVisibility(bool local,bool model){showLocal=local;showModel=model;update();}
    /** @brief 切換雙窗輔助線顯示，不影響點雲與處理結果。
     * Toggle overlays in both panes without changing clouds or processing results.
     * @param enabled true 隱藏輔助線。 / True hides overlays.
     */
    void setPileOnly(bool enabled){pileOnly=enabled;update();}
    /**
     * @brief 切換拍照模式，控制文字與座標標記顯示。 / Toggle photo mode controlling text and coordinate annotations.
     * @param[in] enabled true 啟用拍照模式，隱藏文字與座標標記。 / True enables photo mode hiding text and coordinate annotations.
     * @par 輸出與副作用 / Output and effects
     * 無回傳值；輸出為上述原地資料更新或物件／繪圖狀態變更。 / No return value; output is the in-place data or object/rendering state update described above.
     */
    void setPhotoMode(bool enabled){photoMode=enabled;update();}
    /**
     * @brief 擷取包含左右窗格及當前覆蓋圖層的畫面。 / Capture both panes with their current overlays.
     * @par 輸入 / Input
     * 無顯式參數；成員函數讀取目前物件狀態。 / No explicit parameters; methods use current object state.
     * @return 並列視窗影像；尚未就緒時為空 QImage。 / Combined viewer image, or a null QImage if not ready.
     */
    QImage captureView(){return ready?grabFramebuffer():QImage{};}
    /**
     * @brief 查詢 OpenGL 顯示資源是否可用。 / Query OpenGL rendering readiness.
     * @par 輸入 / Input
     * 無顯式參數；成員函數讀取目前物件狀態。 / No explicit parameters; methods use current object state.
     * @return true 表示 OpenGL 已可繪製。 / True when OpenGL is ready to render.
     */
    bool glReady() const {return ready;}
    /**
     * @brief 重設縮放、平移及視角並排程重繪。 / Reset zoom, translation and orientation, then schedule repaint.
     * @par 輸入 / Input
     * 無顯式參數；成員函數讀取目前物件狀態。 / No explicit parameters; methods use current object state.
     * @par 輸出與副作用 / Output and effects
     * 無回傳值；輸出為上述原地資料更新或物件／繪圖狀態變更。 / No return value; output is the in-place data or object/rendering state update described above.
     */
    void reset(){zoom=1;panX=panY=0;yaw=-35;pitch=-55;update();}
};

/**
 * @brief 解析命令列，執行無視窗驗證或啟動非同步 Qt 介面。 / Parse arguments and run headless checks or the asynchronous Qt UI.
 * @param[in] argc 命令列參數個數，含程式名稱。 / Argument count including program name.
 * @param[in] argv 以空字元結束的命令列參數；由應用程式物件解析。 / Null-terminated command-line arguments parsed by the application object.
 * @return 程序結束碼：0 為成功，非零為驗證、處理或 OpenGL 錯誤。 / Process exit code: zero on success, nonzero for validation, processing or OpenGL errors.
 */
int main(int argc,char** argv) {
    // --check 不建立 GUI，因此可在無桌面環境驗證完整處理。
    // --check uses no GUI, allowing full processing without a desktop.
    bool check=false;for(int i=1;i<argc;++i)if(QString::fromLocal8Bit(argv[i])=="--check")check=true;
    QSurfaceFormat fmt;fmt.setVersion(3,3);fmt.setProfile(QSurfaceFormat::CoreProfile);fmt.setDepthBufferSize(24);QSurfaceFormat::setDefaultFormat(fmt);
    std::unique_ptr<QCoreApplication> app;
    if(check)app=std::make_unique<QCoreApplication>(argc,argv);else app=std::make_unique<QApplication>(argc,argv);
    QCoreApplication::setApplicationName("Outdoor Stock Volume");
    QCommandLineParser parser;parser.setApplicationDescription("室外料堆點雲：密度自適應去雜點、ROI、表面補償與體積（座標單位：公尺）");parser.addHelpOption();
    parser.addOption({"smoke-test","自動關閉視窗以驗證 GL 釋放：loaded 或 loading","mode","loaded"});
    parser.addOption({"no-object-occlusions","停用機械遮擋下的獨立料面／地面重建"});
    parser.addOption({"no-wall-seams","停用靠牆實測／模型接縫補償"});
    parser.addOption({"no-large-gaps","停用封閉大缺口曲面補償"});
    parser.addOption({"no-small-gaps","停用 0.1 m 小缺口、稀疏料面約束與最終封閉孔洞補償"});
    parser.addOption({"no-completion","停用料堆表面補償"});
    parser.addOption({"completion-mode","補償頂部模式：auto 自動、pointed 尖頂、flat 平頂；GUI 未指定時於載入前詢問","mode","auto"});
    parser.addOption({"no-repose","停用實測安息角的柔性側坡上限"});
    parser.addOption({"repose-angle","側坡上限參考角（度，5..65；0 由實測側坡估計）","degrees","0"});
    parser.addOption({"fill-spacing","補點 XY 間距（m，0.15..1）","meters","0.25"});
    parser.addOption({"fill-tension","缺測料面平直化強度（0..2；0 保留原曲面）","strength","0.5"});
    parser.addOption({"fill-sections","缺測面截面平直化強度（0..1；0 保留先前張力曲面）","strength","0.5"});
    parser.addOption({"fill-max-distance","補償至實測的格網路徑距離上限（m，1..40）","meters","20"});
    parser.addOption({"validate-completion","額外遮擋連續側坡以驗證補償"});
    parser.addOption({"no-neighbor-separation","停用有實測低谷證據的鄰堆分隔"});
    parser.addOption({"no-wall-links","停用牆面端點直線補接"});
    parser.addOption({"wall-max-gap","推估牆線最大補接長度（m，1..150）","meters","80"});
    parser.addOption({"no-walls","停用牆面偵測與 ROI 牆面屏障"});
    parser.addOption({"no-object-filter","停用 ROI 中疑似工程車／剛性物件排除"});
    parser.addOption({"no-roi","停用自動單一料堆 ROI"});
    parser.addOption({"roi-height","ROI 種子最小離地高度（m）","meters","0.4"});
    parser.addOption({"fixed-roi-core","ROI 核心僅使用指定半徑，不對小料堆自動縮小"});
    parser.addOption({"roi-core-radius","ROI 寬度篩選開運算半徑（m）","meters","3.0"});
    parser.addOption({"roi-bridge","ROI 閉運算半徑（m，小缺口連接）","meters","1.0"});
    parser.addOption({"no-ground","停用地平面估計與歸零"});
    parser.addOption({"force-component-denoise","不論原始密度皆啟用體素小群去雜點"});
    parser.addOption({"no-component-denoise","停用體素後的小群與局部表面去雜點，保留原半徑過濾"});
    parser.addOption({"no-surface-denoise","停用體素後的局部表面離群檢查，保留小群清理"});
    parser.addOption({"noise-component-radius","體素小群連通半徑（m，0.1..1）","meters","0.2"});
    parser.addOption({"noise-min-component-voxels","保留連通群的最少體素點數（1..10000）","count","50"});
    parser.addOption({"no-denoise","停用原始半徑與體素小群兩階段去雜點"});
    parser.addOption({"noise-radius","去雜點搜尋半徑（公尺，0.001..100）","meters","0.2"});
    parser.addOption({"noise-min-neighbors","半徑內最少其他點數","count","4"});
    parser.addOption({"check","無 GUI 執行完整處理，輸出統計與體積"});parser.addPositionalArgument("path","PLY 檔案或目錄", "[path]");parser.process(*app);
    const bool smokeTest=parser.isSet("smoke-test");
    const QString smokeMode=parser.value("smoke-test");
    if(smokeTest&&smokeMode!="loaded"&&smokeMode!="loading") {std::cerr<<"Invalid smoke-test mode\n";return 1;}
    const bool alignGround=!parser.isSet("no-ground");
    DenoiseOptions denoise;denoise.enabled=!parser.isSet("no-denoise");
    bool radiusOk=false,countOk=false;
    denoise.radius=parser.value("noise-radius").toDouble(&radiusOk);
    auto minimum=parser.value("noise-min-neighbors").toULongLong(&countOk);denoise.minNeighbors=size_t(minimum);
    if(!radiusOk||!countOk||!std::isfinite(denoise.radius)||denoise.radius<.001||denoise.radius>100||!minimum) {
        std::cerr<<"Invalid noise radius or neighbor count\n";return 1;
    }
    denoise.componentFilter=!parser.isSet("no-component-denoise");
    denoise.surfaceFilter=!parser.isSet("no-surface-denoise");
    denoise.denseComponentsOnly=!parser.isSet("force-component-denoise");
    bool componentRadiusOk=false,componentCountOk=false;
    denoise.componentRadius=parser.value("noise-component-radius").toDouble(&componentRadiusOk);
    denoise.minComponentVoxels=size_t(parser.value("noise-min-component-voxels").toULongLong(&componentCountOk));
    if(!componentRadiusOk||!componentCountOk||!std::isfinite(denoise.componentRadius)||denoise.componentRadius<.1||denoise.componentRadius>1||!denoise.minComponentVoxels||denoise.minComponentVoxels>10000){std::cerr<<"Invalid component denoise parameters\n";return 1;}
    WallOptions walls;walls.enabled=!parser.isSet("no-walls");walls.connectGaps=!parser.isSet("no-wall-links");
    bool wallGapOk=false;walls.maxGap=parser.value("wall-max-gap").toDouble(&wallGapOk);
    if(!wallGapOk||!std::isfinite(walls.maxGap)||walls.maxGap<1||walls.maxGap>150){std::cerr<<"Invalid wall gap limit\n";return 1;}
    RoiOptions roi;roi.enabled=!parser.isSet("no-roi");roi.excludeObjects=!parser.isSet("no-object-filter");roi.adaptiveCore=!parser.isSet("fixed-roi-core");
    roi.separateNeighbors=!parser.isSet("no-neighbor-separation");
    bool heightOk=false,bridgeOk=false,coreOk=false;
    roi.minHeight=parser.value("roi-height").toDouble(&heightOk);
    roi.coreRadius=parser.value("roi-core-radius").toDouble(&coreOk);
    roi.bridgeDistance=parser.value("roi-bridge").toDouble(&bridgeOk);
    if(!heightOk||!bridgeOk||!coreOk||!std::isfinite(roi.coreRadius)||roi.coreRadius<0||roi.coreRadius>5||!std::isfinite(roi.minHeight)||roi.minHeight<roi.keepHeight||!std::isfinite(roi.bridgeDistance)||roi.bridgeDistance<0||roi.bridgeDistance>5){std::cerr<<"Invalid ROI height or bridge radius\n";return 1;}
    CompletionOptions fill;fill.enabled=!parser.isSet("no-completion");fill.validate=parser.isSet("validate-completion");fill.smallGaps=!parser.isSet("no-small-gaps");fill.largeGaps=!parser.isSet("no-large-gaps");fill.wallSeams=!parser.isSet("no-wall-seams");fill.objectOcclusions=!parser.isSet("no-object-occlusions");
    QString completionMode=parser.value("completion-mode");
    if(completionMode=="pointed")fill.topMode=CompletionTopMode::Pointed;
    else if(completionMode=="flat")fill.topMode=CompletionTopMode::Flat;
    else if(completionMode!="auto"){std::cerr<<"Invalid completion mode: use auto, pointed or flat\n";return 1;}
    bool spacingOk=false,distanceOk=false;fill.spacing=parser.value("fill-spacing").toDouble(&spacingOk);fill.maxExtrapolation=parser.value("fill-max-distance").toDouble(&distanceOk);
    if(!spacingOk||!distanceOk||!std::isfinite(fill.spacing)||fill.spacing<.15||fill.spacing>1||!std::isfinite(fill.maxExtrapolation)||fill.maxExtrapolation<1||fill.maxExtrapolation>40){std::cerr<<"Invalid completion parameters\n";return 1;}
    bool tensionOk=false;fill.surfaceTension=parser.value("fill-tension").toDouble(&tensionOk);
    if(!tensionOk||!std::isfinite(fill.surfaceTension)||fill.surfaceTension<0||fill.surfaceTension>2){std::cerr<<"Invalid surface tension\n";return 1;}
    bool sectionsOk=false;fill.sectionStraightening=parser.value("fill-sections").toDouble(&sectionsOk);
    if(!sectionsOk||!std::isfinite(fill.sectionStraightening)||fill.sectionStraightening<0||fill.sectionStraightening>1){std::cerr<<"Invalid section straightening\n";return 1;}
    fill.repose=!parser.isSet("no-repose");bool reposeOk=false;fill.reposeAngle=parser.value("repose-angle").toDouble(&reposeOk);
    if(!reposeOk||!std::isfinite(fill.reposeAngle)||fill.reposeAngle<0||(fill.reposeAngle>0&&fill.reposeAngle<5)||fill.reposeAngle>65){std::cerr<<"Invalid repose angle\n";return 1;}
    if(!check&&!smokeTest&&fill.enabled&&!parser.isSet("completion-mode")) {
        const QStringList choices{completionTopModeName(CompletionTopMode::Automatic),completionTopModeName(CompletionTopMode::Pointed),completionTopModeName(CompletionTopMode::Flat)};
        bool accepted=false;
        QString choice=QInputDialog::getItem(nullptr,"選擇料面補償方式","尖頂：允許缺測堆頂向上延伸\n平頂：依高位量測限制推估頂高\n自動：由量測擬合選擇",choices,0,false,&accepted);
        if(!accepted)return 0;
        int selected=choices.indexOf(choice);
        fill.topMode=selected==1?CompletionTopMode::Pointed:selected==2?CompletionTopMode::Flat:CompletionTopMode::Automatic;
    }
    QStringList files;
    for(const auto& path:parser.positionalArguments()) {
        QFileInfo info(path);
        if(info.isDir()){QDir dir(path);for(const auto& name:dir.entryList({"*.ply","*.PLY"},QDir::Files,QDir::Name))files<<dir.absoluteFilePath(name);}
        else files<<info.absoluteFilePath();
    }
    if(check) {
        if(files.isEmpty()){std::cerr<<"No PLY input\n";return 1;}
        bool failed=false;
        for(const auto& path:files){auto c=processCloud(path,1,denoise,alignGround,&roi,&walls,&fill);std::cout<<path.toStdString()<<": ";if(!c.error.isEmpty()){std::cout<<c.error.toStdString()<<'\n';failed=true;}else std::cout<<c.originalCount<<" -> "<<c.denoisedCount<<" after denoise (removed "<<c.noiseRemoved<<") -> "<<c.reducedCount<<" points (0.1 m)\n";
            if(c.componentDenoise.attempted){const auto& d=c.componentDenoise;std::cout<<"  post-wall voxel denoise: removed "<<d.removedCount<<" voxel points / "<<d.removedComponents<<" components; surface residuals "<<d.surfaceRemovedCount<<"; retained "<<c.voxelFilteredCount<<"; components "<<d.components;if(!d.message.isEmpty())std::cout<<"; "<<d.message.toStdString();std::cout<<"\n";}
            if(c.error.isEmpty()&&alignGround) {
                const auto& g=c.ground;
                if(g.valid)std::cout<<"  ground: Z = "<<g.a<<" X + "<<g.b<<" Y + "<<g.c<<"; support "<<g.inliers<<"/"<<g.candidates<<"; below "<<g.belowRatio<<"; RMSE "<<g.rmse<<" m; normalized to Z=0\n";
                if(g.valid&&g.supportRefined)std::cout<<"  ground selection: stronger low representatives replaced a weak downward-biased fit\n";
                if(g.valid&&g.dominantLayer)std::cout<<"  ground representatives: dominant measured layer replaced weak low-quantile fit\n";
                if(!g.valid)std::cout<<"  ground unavailable: "<<g.error.toStdString()<<"\n";
            }
            if(c.walls) {
                std::cout<<"  walls: "<<c.walls->wallCount<<" segments; "<<c.walls->seedPatches<<" seed patches; contact fragments "<<c.walls->contactFragments<<"; removed "<<c.walls->removedCount<<"; retained "<<c.wallFilteredCount<<" points; inferred links "<<c.walls->inferredCount<<" ("<<c.walls->inferredLength<<" m)";
                if(c.walls->residualRemovedCount)std::cout<<"; residual refinement "<<c.walls->residualRemovedCount<<" points / "<<c.walls->capFragments<<" thin cap patches";
                if(!c.walls->error.isEmpty())std::cout<<"; "<<c.walls->error.toStdString();
                std::cout<<"\n";
            }
            if(c.roi) {
                if(c.roi->valid)std::cout<<"  ROI: "<<c.roi->pointCount<<" points; area "<<c.roi->area<<" m2; unmeasured "<<c.roi->missingArea<<" m2; contact cells recovered "<<c.roi->contactCells<<"; seed cells "<<c.roi->seedCells<<"; core radius "<<c.roi->usedCoreRadius<<" m"<<(c.roi->coreAdapted?" (adapted)":"")<<"\n";
                else std::cout<<"  ROI unavailable: "<<c.roi->error.toStdString()<<"\n";
                if(c.roi->neighborExcludedCells)std::cout<<"  ROI neighbor exclusion: "<<c.roi->neighborRemovedCells<<" ROI cells removed; "<<c.roi->neighborExcludedCells<<" forbidden cells; elevated threshold "<<c.roi->neighborHeightThreshold<<" m\n";
                if(!c.roi->islandPoints.empty())std::cout<<"  ROI measured surface islands: "<<c.roi->islandPoints.size()<<" restored observations\n";
                if(c.roi->lowCells)std::cout<<"  ROI measured-boundary recovery: "<<c.roi->lowCells<<" measured cells\n";
                if(!c.roi->fringePoints.empty())std::cout<<"  ROI fine boundary: "<<c.roi->fringePoints.size()<<" measured points / "<<c.roi->fringeFootprint.size()<<" fine cells\n";
            }
            if(c.roi&&c.roi->objects) {
                const auto& o=*c.roi->objects;
                std::cout<<"  rigid objects: "<<o.candidates.size()<<"; ROI excluded "<<o.removedPoints<<" points; components "<<o.components;
                if(!o.error.isEmpty())std::cout<<"; "<<o.error.toStdString();
                std::cout<<"\n";
                for(const auto& b:o.candidates)std::cout<<"    size "<<b.length<<" x "<<b.width<<" x "<<b.high.z-b.low.z<<" m; vertical "<<b.verticalFraction<<"; roof "<<b.roofFraction<<"\n";
            }
            if(c.completion) {
                const auto& f=*c.completion;
                if(f.sparseConstraintCells)std::cout<<"  sparse surface: "<<f.sparseConstraintCells<<" constrained cells; "<<f.sparseMeasurements.size()<<" retained observations; "<<f.sparseFillPoints<<" densified model points\n";
                if(f.objectOcclusionPoints||f.objectOcclusionRejected)std::cout<<"  object occlusions: "<<f.objectOcclusionPoints<<" background model points; ground Z=0 "<<f.objectGroundPoints<<"; unknown fine cells "<<f.objectOcclusionRejected<<"\n";
                if(f.finalHolePoints)std::cout<<"  final enclosed holes: "<<f.finalHolePatches<<" patches / "<<f.finalHolePoints<<" harmonic model points\n";
                std::cout<<"  completion mode: "<<completionMode.toStdString()<<"\n";
                if(f.valid)std::cout<<"  completion: "<<f.modelName.toStdString()<<"; anchors "<<f.anchors<<"; median fit error "<<f.fitMedianError<<" m; local "<<f.local.size()<<"; model "<<f.model.size()<<"; enclosed model fill "<<f.enclosedModelCells<<"; small gaps "<<f.smallGapLocalPoints<<" local + "<<f.smallGapModelPoints<<" model; large gaps "<<f.largeGapPatches<<" patches / "<<f.largeGapPoints<<" points; wall seam "<<f.wallSeamPoints<<" points; unknown "<<f.unknownCells<<"; peak hypotheses "<<f.peakLow<<".."<<f.peakHigh<<" m; flat top "<<f.flatTopHeight<<" m; applied tension "<<f.appliedTension<<"; section straightening "<<fill.sectionStraightening<<"\n";
                if(f.valid&&(f.allocatedCells>fill.maxCells||f.fineTiles))std::cout<<"  completion resources: "<<f.activeCells<<" active / "<<f.allocatedCells<<" allocated coarse cells; fine tiles "<<f.fineTiles<<"\n";
                else if(!f.valid)std::cout<<"  completion unavailable: "<<f.error.toStdString()<<"\n";
                if(f.reposeApplied) {
                    std::cout<<"  repose: "<<f.reposeAngle<<" deg; ";
                    if(f.measuredRepose.valid)std::cout<<"measured median "<<f.measuredRepose.angle<<" deg; IQR "<<f.measuredRepose.lowerQuartile<<".."<<f.measuredRepose.upperQuartile<<" deg; ";
                    else std::cout<<"manual angle; measured calibration unavailable; ";
                    std::cout<<"patches "<<f.measuredRepose.samples<<"; steep cells "<<f.reposeSlopeCells<<"; preserved top "<<f.reposeTopCells<<"; slope excess RMS "<<f.reposeExcessBefore<<".."<<f.reposeExcessAfter<<"\n";
                }
                else if(!f.reposeNote.isEmpty())std::cout<<"  repose: "<<f.reposeNote.toStdString()<<"\n";
            }
            if(c.completion&&!c.completion->wallSeamError.isEmpty())std::cout<<"  wall seams skipped: "<<c.completion->wallSeamError.toStdString()<<"\n";
            if(c.completion&&!c.completion->largeGapError.isEmpty())std::cout<<"  large gaps skipped: "<<c.completion->largeGapError.toStdString()<<"\n";
            if(c.completion&&!c.completion->objectOcclusionError.isEmpty())std::cout<<"  object occlusions skipped: "<<c.completion->objectOcclusionError.toStdString()<<"\n";
            if(c.completion&&!c.completion->smallGapError.isEmpty())std::cout<<"  small gaps skipped: "<<c.completion->smallGapError.toStdString()<<"\n";
            if(c.volume) {
                const auto& v=*c.volume;
                if(v.valid)std::cout<<std::setprecision(12)<<"  volume: "<<v.volume<<" m3; grid 0.1 x 0.1 m; mean height "<<v.meanHeight<<" m; covered area "<<v.coveredArea<<" m2; cells "<<v.occupiedCells<<"; measured-only "<<v.measuredVolume<<" m3; measured cells "<<v.measuredCells<<"; estimate-only cells "<<v.estimateOnlyCells<<"; mixed cells "<<v.mixedCells<<"; points "<<v.measuredPoints<<" measured + "<<v.estimatedPoints<<" estimated; invalid "<<v.invalidPoints<<"; below ground "<<v.belowGroundPoints<<std::setprecision(6)<<"\n";
                else std::cout<<"  volume unavailable: "<<v.error.toStdString()<<"\n";
            }
            if(c.meshVolume){const auto& m=*c.meshVolume;
                if(m.valid)std::cout<<std::setprecision(12)<<"  mesh volume: "<<m.volume<<" m3; projected area "<<m.coveredArea<<" m2; vertices "<<m.vertices<<"; triangles "<<m.triangles<<"; rejected long-edge triangles "<<m.rejectedTriangles<<"; max edge "<<m.maxEdge<<" m"<<std::setprecision(6)<<"\n";
                else std::cout<<"  mesh volume unavailable: "<<m.error.toStdString()<<"\n";
            }
            if(c.completionValidation) {const auto& v=*c.completionValidation;std::cout<<"  holdout: "<<v.reconstructed<<"/"<<v.targets<<" cells; RMSE "<<v.rmse<<" m; MAE "<<v.mae<<" m; "<<v.error.toStdString()<<"\n";}
        }
        return failed?1:0;
    }
    QWidget window;window.setWindowTitle("Outdoor Stock Volume · 室外料堆點雲比較");
    auto* layout=new QVBoxLayout(&window);auto* toolbar=new QHBoxLayout;
    auto* open=new QPushButton("開啟 PLY");auto* reset=new QPushButton("重設視角");auto* status=new QLabel("尚未載入點雲");
    auto* exportButton=new QPushButton("匯出 PLY");exportButton->setEnabled(false);
    exportButton->setToolTip("匯出完整處理後實測與補償點（XYZ、強度），不受顯示點數與圖層開關影響");
    toolbar->addWidget(open);toolbar->addWidget(exportButton);toolbar->addWidget(reset);
    auto* localToggle=new QCheckBox("局部補點");auto* modelToggle=new QCheckBox("模型推估");localToggle->setChecked(true);modelToggle->setChecked(true);
    auto* displayMode=new QComboBox;
    displayMode->addItems({"點雲與輔助線","僅點雲"});
    displayMode->setToolTip("兩種模式皆保留左側原始點雲與右側處理結果；切換輔助線與座標顯示");
    auto* photoToggle=new QCheckBox("拍照模式");
    photoToggle->setToolTip("只隱藏視窗內文字、世界原點座標軸與左下角方向圖；保留原始點雲、網格及所有輔助線框");
    auto* captureButton=new QPushButton("擷取照片");captureButton->setEnabled(false);
    captureButton->setToolTip("將當前左右視窗並列儲存為一張 PNG，保留視角、圖層與拍照模式設定");
    toolbar->addWidget(displayMode);toolbar->addWidget(localToggle);toolbar->addWidget(modelToggle);toolbar->addWidget(photoToggle);toolbar->addWidget(captureButton);status->setWordWrap(true);status->setSizePolicy(QSizePolicy::Ignored,QSizePolicy::Preferred);toolbar->addWidget(status,1);layout->addLayout(toolbar);
    auto* summaryRow=new QHBoxLayout;
    auto* summary=new QLabel("開啟 PLY 以檢視料堆與計算體積");summary->setWordWrap(true);summary->setSizePolicy(QSizePolicy::Ignored,QSizePolicy::Preferred);
    auto* completionModeLabel=new QLabel(fill.enabled?"補償："+completionTopModeName(fill.topMode):"補償：停用");
    completionModeLabel->setToolTip("啟動時選定的頂部重建方式；體積與匯出使用此方式的完整補償結果");
    summaryRow->addWidget(completionModeLabel);summaryRow->addWidget(summary,1);
    auto* detailToggle=new QToolButton;detailToggle->setText("詳細資訊");detailToggle->setCheckable(true);summaryRow->addWidget(detailToggle);layout->addLayout(summaryRow);
    auto* details=new QPlainTextEdit;details->setReadOnly(true);details->setMaximumHeight(150);details->hide();layout->addWidget(details);
    QObject::connect(detailToggle,&QToolButton::toggled,details,&QWidget::setVisible);
    auto* legend=new QLabel("<span style='color:#a07800'>黃：ROI</span>　<span style='color:#008b8b'>青：局部補點</span>　<span style='color:#bd6e00'>橙：模型推估</span>　<span style='color:#b53b96'>紫紅：牆面</span>　<span style='color:#c94040'>紅虛線：推估牆</span>　<span style='color:#198347'>綠框：排除物件</span>　淡藍虛線：模型範圍");legend->setWordWrap(true);layout->addWidget(legend);
    auto* viewer=new Viewer;layout->addWidget(viewer,1);
    QObject::connect(displayMode,QOverload<int>::of(&QComboBox::currentIndexChanged),viewer,
                     [viewer](int index){viewer->setPileOnly(index==1);});
    layout->addWidget(new QLabel("左鍵旋轉 · 右鍵／Shift＋左鍵平移 · 滾輪縮放 · 雙擊重設 · 左右共用視角與高度色階"));
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 讀取勾選框並更新補點圖層顯示。 / Read checkboxes and update fill-layer visibility.
     * @par 輸入與捕獲 / Input and captures
     * 無顯式參數；捕獲值提供目前函數作用域的設定與狀態。 / No explicit parameters; captures provide settings and state from the enclosing scope.
     * @par 輸出與副作用 / Output and effects
     * 無回傳值；依上述功能更新捕獲的容器、狀態或繪圖輸出。 / No return value; updates captured containers, state or rendering as described above.
     * @endcond
     */
    auto updateFill=[=]{viewer->setFillVisibility(localToggle->isChecked(),modelToggle->isChecked());};
    QObject::connect(photoToggle,&QCheckBox::toggled,viewer,
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 依勾選狀態更新拍照模式。 / Update photo mode from the checkbox.
     * @param[in] enabled 比較或判斷用的輸入值，型別見函數簽章。 / Input value for comparison or membership; see signature for type.
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @par 輸出與副作用 / Output and effects
     * 無回傳值；依上述功能更新捕獲的容器、狀態或繪圖輸出。 / No return value; updates captured containers, state or rendering as described above.
     * @endcond
     */
    [viewer](bool enabled){viewer->setPhotoMode(enabled);});
    QObject::connect(localToggle,&QCheckBox::toggled,viewer,
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 勾選變更後重新讀取兩個補點圖層狀態。 / Refresh both fill-layer states after a checkbox change.
     * @par 輸入與捕獲 / Input and captures
     * 未命名參數由回呼協定傳入，本實作不使用；捕獲值提供目前函數作用域的設定與狀態。 / unnamed callback arguments are unused; captures provide settings and state from the enclosing scope.
     * @par 輸出與副作用 / Output and effects
     * 無回傳值；依上述功能更新捕獲的容器、狀態或繪圖輸出。 / No return value; updates captured containers, state or rendering as described above.
     * @endcond
     */
    [=](bool){updateFill();});
    QObject::connect(modelToggle,&QCheckBox::toggled,viewer,
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 勾選變更後重新讀取兩個補點圖層狀態。 / Refresh both fill-layer states after a checkbox change.
     * @par 輸入與捕獲 / Input and captures
     * 未命名參數由回呼協定傳入，本實作不使用；捕獲值提供目前函數作用域的設定與狀態。 / unnamed callback arguments are unused; captures provide settings and state from the enclosing scope.
     * @par 輸出與副作用 / Output and effects
     * 無回傳值；依上述功能更新捕獲的容器、狀態或繪圖輸出。 / No return value; updates captured containers, state or rendering as described above.
     * @endcond
     */
    [=](bool){updateFill();});
    QFutureWatcher<std::shared_ptr<Cloud>> watcher;
    QFutureWatcher<QString> exportWatcher;
    std::shared_ptr<Cloud> currentCloud;
    QString currentPath,exportPath;
    QObject::connect(captureButton,&QPushButton::clicked,&window,
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 擷取當前並列視窗，經儲存對話框以原子寫入存為 PNG。 / Capture the current combined viewer and atomically save PNG after the save dialog.
     * @par 輸入與捕獲 / Input and captures
     * 無顯式參數；捕獲值提供目前函數作用域的設定與狀態。 / No explicit parameters; captures provide settings and state from the enclosing scope.
     * @par 輸出與副作用 / Output and effects
     * 無回傳值；依上述功能更新捕獲的容器、狀態或繪圖輸出。 / No return value; updates captured containers, state or rendering as described above.
     * @endcond
     */
    [&]{
        if(!currentCloud)return;
        // Capture only the combined OpenGL viewer, before showing the save dialog.
        // The frame includes QPainter overlays according to the current photo mode.
        const QImage picture=viewer->captureView();
        if(picture.isNull()){QMessageBox::warning(&window,"擷取失敗","視覺化畫面尚未準備完成，請稍後再試。");return;}
        const QFileInfo source(currentPath);
        QFileDialog dialog(&window,"儲存並列視窗照片",source.dir().filePath(source.completeBaseName()+"_comparison.png"),"PNG 圖片 (*.png)");
        dialog.setAcceptMode(QFileDialog::AcceptSave);dialog.setDefaultSuffix("png");
        if(dialog.exec()!=QDialog::Accepted||dialog.selectedFiles().isEmpty())return;
        QString path=dialog.selectedFiles().front();
        if(QFileInfo(path).suffix().compare("png",Qt::CaseInsensitive)!=0) {
            path+=".png";
            if(QFileInfo::exists(path)&&QMessageBox::question(&window,"覆寫圖片","圖片已存在，是否覆寫？",QMessageBox::Yes|QMessageBox::No,QMessageBox::No)!=QMessageBox::Yes)return;
        }
        QSaveFile output(path);
        if(!output.open(QIODevice::WriteOnly)||!picture.save(&output,"PNG")||!output.commit()) {
            QMessageBox::warning(&window,"儲存照片失敗","無法儲存 PNG："+output.errorString());return;
        }
        status->setText("已儲存照片："+QFileInfo(path).fileName());status->setToolTip(path);
    });
    QObject::connect(exportButton,&QPushButton::clicked,&window,
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 背景匯出點雲，將例外轉成 UI 錯誤訊息。 / Export in the background and convert exceptions to UI error text.
     * @par 輸入與捕獲 / Input and captures
     * 無顯式參數；捕獲值提供目前函數作用域的設定與狀態。 / No explicit parameters; captures provide settings and state from the enclosing scope.
     * @return 空字串表示成功，否則為錯誤訊息。 / Empty string on success, otherwise error text.
     * @endcond
     */
    [&]{
        if(!currentCloud)return;
        const QFileInfo source(currentPath);
        QString path=QFileDialog::getSaveFileName(&window,"匯出處理後點雲",source.dir().filePath(source.completeBaseName()+"_processed.ply"),"PLY (*.ply)");
        if(path.isEmpty())return;
        if(QFileInfo(path).suffix().compare("ply",Qt::CaseInsensitive)!=0)path+=".ply";
        if(QFileInfo(path).canonicalFilePath()==source.canonicalFilePath()) {
            QMessageBox::warning(&window,"無法匯出","請選擇其他檔名，保留原始點雲。");return;
        }
        exportPath=path;exportButton->setEnabled(false);open->setEnabled(false);status->setText("匯出中："+QFileInfo(path).fileName());
        auto snapshot=currentCloud;
        exportWatcher.setFuture(QtConcurrent::run(
        /**
         * @cond LOCAL_CALLBACKS
         * @brief 背景匯出點雲，將例外轉成 UI 錯誤訊息。 / Export in the background and convert exceptions to UI error text.
         * @par 輸入與捕獲 / Input and captures
         * 無顯式參數；捕獲值提供目前函數作用域的設定與狀態。 / No explicit parameters; captures provide settings and state from the enclosing scope.
         * @return 空字串表示成功，否則為錯誤訊息。 / Empty string on success, otherwise error text.
         * @endcond
         */
        [snapshot,path]{
            try{exportProcessedPly(path,*snapshot);return QString{};}
            catch(const std::exception& e){return QString::fromUtf8(e.what());}
        }));
    });
    QObject::connect(&exportWatcher,&QFutureWatcher<QString>::finished,&window,
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 接收匯出結果並恢復按鈕，顯示成功或錯誤。 / Receive export results, restore buttons and show success or failure.
     * @par 輸入與捕獲 / Input and captures
     * 無顯式參數；捕獲值提供目前函數作用域的設定與狀態。 / No explicit parameters; captures provide settings and state from the enclosing scope.
     * @par 輸出與副作用 / Output and effects
     * 無回傳值；依上述功能更新捕獲的容器、狀態或繪圖輸出。 / No return value; updates captured containers, state or rendering as described above.
     * @endcond
     */
    [&]{
        open->setEnabled(true);exportButton->setEnabled(true);
        const QString error=exportWatcher.result();
        if(error.isEmpty()){status->setText("已匯出："+QFileInfo(exportPath).fileName());status->setToolTip(exportPath);}
        else {status->setText("匯出失敗");QMessageBox::warning(&window,"匯出失敗",error);}
    });
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 更新載入狀態並啟動背景完整點雲處理。 / Update loading state and start background full-cloud processing.
     * @param[in] path 來源 PLY 路徑。 / Source PLY path.
     * @par 輸入與捕獲 / Input and captures
     * 捕獲值提供目前函數作用域的設定與狀態。 / captures provide settings and state from the enclosing scope.
     * @par 輸出與副作用 / Output and effects
     * 無回傳值；依上述功能更新捕獲的容器、狀態或繪圖輸出。 / No return value; updates captured containers, state or rendering as described above.
     * @endcond
     */
    auto load=[&](const QString& path){
        open->setEnabled(false);exportButton->setEnabled(false);captureButton->setEnabled(false);status->setText("處理中："+QFileInfo(path).fileName());status->setToolTip(path);summary->setText("正在處理點雲與計算體積…");details->clear();
        watcher.setFuture(QtConcurrent::run(
        /**
         * @cond LOCAL_CALLBACKS
         * @brief 背景執行完整點雲處理並保留結果生命週期。 / Run full-cloud processing in the background and retain its result.
         * @par 輸入與捕獲 / Input and captures
         * 無顯式參數；捕獲值提供目前函數作用域的設定與狀態。 / No explicit parameters; captures provide settings and state from the enclosing scope.
         * @return 共用 Cloud 結果，失敗原因存於 error。 / Shared Cloud result, with failure in error.
         * @endcond
         */
        [path,denoise,alignGround,roi,walls,fill]{return std::make_shared<Cloud>(processCloud(path,1000000,denoise,alignGround,&roi,&walls,&fill));}));
    };
    QObject::connect(&watcher,&QFutureWatcher<std::shared_ptr<Cloud>>::finished,&window,
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 接收處理結果，更新視窗、摘要、詳細報告及可用按鈕。 / Receive processing results and update the viewer, summaries, details and controls.
     * @par 輸入與捕獲 / Input and captures
     * 無顯式參數；捕獲值提供目前函數作用域的設定與狀態。 / No explicit parameters; captures provide settings and state from the enclosing scope.
     * @par 輸出與副作用 / Output and effects
     * 無回傳值；依上述功能更新捕獲的容器、狀態或繪圖輸出。 / No return value; updates captured containers, state or rendering as described above.
     * @endcond
     */
    [&]{
        auto c=watcher.result();open->setEnabled(true);
        if(!c->error.isEmpty()){status->setText("失敗："+c->error);summary->setText("載入失敗");summary->setToolTip({});details->setPlainText(c->error);}
        else {
            currentCloud=c;currentPath=status->toolTip();
            viewer->setCloud(c);status->setText("已載入："+QFileInfo(status->toolTip()).fileName());
            QStringList info;
            info<<QString("點數：原始 %1 · 去雜點後 %2（移除 %3）· 降取樣後 %4 · 顯示 %5／%6").arg(qulonglong(c->originalCount)).arg(qulonglong(c->denoisedCount)).arg(qulonglong(c->noiseRemoved)).arg(qulonglong(c->reducedCount)).arg(qulonglong(c->before.size())).arg(qulonglong(c->after.size()));
            if(c->componentDenoise.attempted){const auto& d=c->componentDenoise;info<<QString("去牆後體素去雜點：移除 %1 體素點／%2 群 · 保留 %3 點 · 連通群 %4 · 其中表面離群點 %5").arg(qulonglong(d.removedCount)).arg(qulonglong(d.removedComponents)).arg(qulonglong(c->voxelFilteredCount)).arg(qulonglong(d.components)).arg(qulonglong(d.surfaceRemovedCount));if(!d.message.isEmpty())info<<d.message;}
            info<<(c->ground.valid?QString("地面：Z=0 m · RMSE %1 m").arg(c->ground.rmse,0,'f',3):"地面："+c->ground.error);
            if(c->ground.supportRefined)info<<"地面選擇：同組低位代表點的較強支撐平面（弱擬合偏低檢查）";
            if(c->ground.dominantLayer)info<<"地面代表點：主要量測層（低位雜層檢查後採用）";
            if(c->walls){const auto& w=*c->walls;info<<QString("牆面：%1 段 · 移除 %2 點 · 推估連接 %3 段／%4 m").arg(qulonglong(w.wallCount)).arg(qulonglong(w.removedCount)).arg(qulonglong(w.inferredCount)).arg(w.inferredLength,0,'f',1);if(!w.error.isEmpty())info<<w.error;}
            if(c->walls&&c->walls->residualRemovedCount)info<<QString("補接後殘牆清理：%1 點 · 薄牆頂 %2 片").arg(qulonglong(c->walls->residualRemovedCount)).arg(qulonglong(c->walls->capFragments));
            if(c->roi){const auto& r=*c->roi;info<<(r.valid?QString("ROI：%1 點 · %2 m² · 無量測 %3 m²").arg(qulonglong(r.pointCount)).arg(r.area,0,'f',2).arg(r.missingArea,0,'f',2):"ROI："+r.error);
                if(r.objects)info<<QString("物件排除：%1 個 · %2 點").arg(qulonglong(r.objects->candidates.size())).arg(qulonglong(r.objects->removedPoints));}
            if(c->roi)info<<QString("ROI 核心半徑：指定 %1 m · 實際 %2 m%3 · 可用種子 %4 格").arg(c->roi->requestedCoreRadius,0,'f',2).arg(c->roi->usedCoreRadius,0,'f',2).arg(c->roi->coreAdapted?"（小料堆自動調整）":"").arg(qulonglong(c->roi->eligibleSeedCells));
            if(c->roi&&c->roi->neighborExcludedCells)info<<QString("鄰堆分隔：移除 %1 個 ROI 格 · 禁止補償 %2 格 · 核心高度 %3 m").arg(qulonglong(c->roi->neighborRemovedCells)).arg(qulonglong(c->roi->neighborExcludedCells)).arg(c->roi->neighborHeightThreshold,0,'f',2);
            if(c->roi&&!c->roi->islandPoints.empty())info<<QString("微小料面恢復：%1 個實測點").arg(qulonglong(c->roi->islandPoints.size()));
            if(c->roi&&c->roi->lowCells)info<<QString("量測邊界恢復：%1 個量測格").arg(qulonglong(c->roi->lowCells));
            if(c->roi&&!c->roi->fringePoints.empty())info<<QString("細緻坡腳恢復：%1 個實測點 · %2 個 0.1 m 細格").arg(qulonglong(c->roi->fringePoints.size())).arg(qulonglong(c->roi->fringeFootprint.size()));
            if(c->completion){const auto& f=*c->completion;
                info<<"補償模式："+completionTopModeName(fill.topMode);
                if(f.valid){info<<QString("補償：局部 %1 點 · 模型 %2 點 · %3 · 擬合誤差 %4 m · 頂高假說 %5–%6 m（推估）").arg(qulonglong(f.local.size())).arg(qulonglong(f.model.size())).arg(f.modelName).arg(f.fitMedianError,0,'f',3).arg(f.peakLow,0,'f',2).arg(f.peakHigh,0,'f',2);
                    if(f.fineTiles||f.allocatedCells>fill.maxCells)info<<QString("補償格網：有效 %1／配置 %2 格 · 細補償 %3 塊").arg(qulonglong(f.activeCells)).arg(qulonglong(f.allocatedCells)).arg(qulonglong(f.fineTiles));
                    info<<QString("模型料面平直化：有效張力 %1／截面強度 %2").arg(f.appliedTension,0,'f',3).arg(fill.sectionStraightening,0,'f',2);
                    if(f.reposeApplied)info<<QString("安息角側坡上限：%1° · 過陡格 %2 · 平頂保留 %3 格 · 超限 RMS %4 → %5").arg(f.reposeAngle,0,'f',2).arg(qulonglong(f.reposeSlopeCells)).arg(qulonglong(f.reposeTopCells)).arg(f.reposeExcessBefore,0,'f',4).arg(f.reposeExcessAfter,0,'f',4);
                    else if(!f.reposeNote.isEmpty())info<<"安息角重建："+f.reposeNote;
                    if(f.sparseConstraintCells)info<<QString("稀疏料面約束：%1 格 · 保留 %2 個實測點 · 補密 %3 點").arg(qulonglong(f.sparseConstraintCells)).arg(qulonglong(f.sparseMeasurements.size())).arg(qulonglong(f.sparseFillPoints));
                    if(f.objectOcclusionPoints||f.objectOcclusionRejected)info<<QString("機械遮擋補償：%1 點（地面歸零 %2 點）· 未知 %3 格").arg(qulonglong(f.objectOcclusionPoints)).arg(qulonglong(f.objectGroundPoints)).arg(qulonglong(f.objectOcclusionRejected));
                    if(f.finalHolePoints)info<<QString("最終封閉孔洞：%1 處 · 補密 %2 點").arg(qulonglong(f.finalHolePatches)).arg(qulonglong(f.finalHolePoints));
                    info<<QString("小缺口：局部 %1／模型 %2 點 · 大缺口 %3 處／%4 點（%5 m²）· 靠牆接縫 %6 點 · 主模型留白 %7 格 · 封閉模型補格 %8").arg(qulonglong(f.smallGapLocalPoints)).arg(qulonglong(f.smallGapModelPoints)).arg(qulonglong(f.largeGapPatches)).arg(qulonglong(f.largeGapPoints)).arg(f.largeGapArea,0,'f',2).arg(qulonglong(f.wallSeamPoints)).arg(qulonglong(f.unknownCells)).arg(qulonglong(f.enclosedModelCells));
                }else info<<"未補償："+f.error;
                for(const auto& error:{f.smallGapError,f.largeGapError,f.wallSeamError,f.objectOcclusionError})if(!error.isEmpty())info<<error;
            }
            if(c->volume&&c->volume->valid){const auto& v=*c->volume;
                summary->setText(QString("<b>料堆體積 %1 m³</b>　有點面積 %2 m²　均高 %3 m　｜　0.1 m 柵格 · 地面 Z=0").arg(v.volume,0,'f',2).arg(v.coveredArea,0,'f',2).arg(v.meanHeight,0,'f',2));
                summary->setToolTip("實測＋可用補償；圖層顯示開關不影響體積。");
                info<<QString("體積：%1 m³ · 僅實測積分 %2 m³ · %3 個有點格 · 純補償格 %4 · 混合格 %5 · 無效點 %6 · 地面下點 %7").arg(v.volume,0,'f',2).arg(v.measuredVolume,0,'f',2).arg(qulonglong(v.occupiedCells)).arg(qulonglong(v.estimateOnlyCells)).arg(qulonglong(v.mixedCells)).arg(qulonglong(v.invalidPoints)).arg(qulonglong(v.belowGroundPoints));
            }else {summary->setText(c->volume?"未計算體積："+c->volume->error:"未計算體積");summary->setToolTip({});}
            if(c->meshVolume){const auto& m=*c->meshVolume;
                if(m.valid){
                    const QString grid=c->volume&&c->volume->valid?QString::number(c->volume->volume,'f',2):QString("無法計算");
                    summary->setText(QString("<b>三角網格 %1 m³</b>　｜　0.1 m 柵格 %2 m³　｜　地面 Z=0").arg(m.volume,0,'f',2).arg(grid));
                    summary->setToolTip("兩種算法使用同一份完整實測與補償點；三角網格最長邊 0.5 m。圖層開關不影響體積。");
                    info<<QString("三角網格：%1 m³ · 投影面積 %2 m² · 均高 %3 m · 頂點 %4 · 三角面 %5 · 排除長邊面 %6 · 最長邊 %7 m").arg(m.volume,0,'f',3).arg(m.coveredArea,0,'f',3).arg(m.meanHeight,0,'f',3).arg(qulonglong(m.vertices)).arg(qulonglong(m.triangles)).arg(qulonglong(m.rejectedTriangles)).arg(m.maxEdge);
                }else info<<"三角網格未計算："+m.error;
            }
            QStringList notices;
            if(c->meshVolume&&!c->meshVolume->valid)notices<<"網格體積未完成";
            if(c->roi&&c->roi->valid&&c->roi->coreAdapted)notices<<QString("小料堆核心 %1 m").arg(c->roi->usedCoreRadius,0,'f',1);
            if(!c->ground.valid)notices<<"無有效地面";
            if(c->roi&&!c->roi->valid)notices<<"ROI 失敗";
            if(c->completion&&!c->completion->valid)notices<<"補償未完成";
            if(c->completion&&(!c->completion->smallGapError.isEmpty()||!c->completion->largeGapError.isEmpty()||!c->completion->wallSeamError.isEmpty()||!c->completion->objectOcclusionError.isEmpty()))notices<<"部分補償略過";
            if(!notices.isEmpty())status->setText(status->text()+" · "+notices.join("／")+"（詳見詳細資訊）");
            details->setPlainText(info.join("\n"));
        }
        exportButton->setEnabled(currentCloud&&!currentCloud->processed.empty());
        captureButton->setEnabled(bool(currentCloud));
    });
    QObject::connect(open,&QPushButton::clicked,&window,
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 選取 PLY 並交由非同步載入流程。 / Select a PLY and pass it to asynchronous loading.
     * @par 輸入與捕獲 / Input and captures
     * 無顯式參數；捕獲值提供目前函數作用域的設定與狀態。 / No explicit parameters; captures provide settings and state from the enclosing scope.
     * @par 輸出與副作用 / Output and effects
     * 無回傳值；依上述功能更新捕獲的容器、狀態或繪圖輸出。 / No return value; updates captured containers, state or rendering as described above.
     * @endcond
     */
    [&]{QString path=QFileDialog::getOpenFileName(&window,"開啟點雲",QDir::currentPath(),"PLY (*.ply *.PLY)");if(!path.isEmpty())load(path);});
    QObject::connect(reset,&QPushButton::clicked,viewer,
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 按鈕事件重設共用相機。 / Reset the shared camera on the button event.
     * @par 輸入與捕獲 / Input and captures
     * 無顯式參數；捕獲值提供目前函數作用域的設定與狀態。 / No explicit parameters; captures provide settings and state from the enclosing scope.
     * @par 輸出與副作用 / Output and effects
     * 無回傳值；依上述功能更新捕獲的容器、狀態或繪圖輸出。 / No return value; updates captured containers, state or rendering as described above.
     * @endcond
     */
    [viewer]{viewer->reset();});
    /**
     * @cond LOCAL_CALLBACKS
     * @brief 排程視窗關閉回歸檢查，先確認 OpenGL 已就緒。 / Schedule window-close regression checks after verifying OpenGL readiness.
     * @par 輸入與捕獲 / Input and captures
     * 無顯式參數；捕獲值提供目前函數作用域的設定與狀態。 / No explicit parameters; captures provide settings and state from the enclosing scope.
     * @par 輸出與副作用 / Output and effects
     * 無回傳值；依上述功能更新捕獲的容器、狀態或繪圖輸出。 / No return value; updates captured containers, state or rendering as described above.
     * @endcond
     */
    auto scheduleClose=[&] {
        QTimer::singleShot(250,&window,
        /**
         * @cond LOCAL_CALLBACKS
         * @brief 確認 GL 可用後關閉測試視窗，初始化失敗則回報結束碼。 / Close the test window after checking GL readiness, reporting initialization failure.
         * @par 輸入與捕獲 / Input and captures
         * 無顯式參數；捕獲值提供目前函數作用域的設定與狀態。 / No explicit parameters; captures provide settings and state from the enclosing scope.
         * @par 輸出與副作用 / Output and effects
         * 無回傳值；依上述功能更新捕獲的容器、狀態或繪圖輸出。 / No return value; updates captured containers, state or rendering as described above.
         * @endcond
         */
        [&] {
            if(!viewer->glReady()){std::cerr<<"Smoke test: OpenGL initialization failed\n";app->exit(2);}
            else window.close();
        });
    };
    if(smokeTest&&smokeMode=="loaded"&&!files.isEmpty())
        QObject::connect(&watcher,&QFutureWatcher<std::shared_ptr<Cloud>>::finished,&window,scheduleClose);
    if(!files.isEmpty())load(files.front());
    if(smokeTest&&(smokeMode=="loading"||files.isEmpty()))scheduleClose();
    window.resize(1400,800);window.show();int result=app->exec();
    // 關閉後不再接收完成回呼，等待背景工作結束後才銷毀視窗與應用程式。
    // Stop completion callbacks and join background processing before destroying GUI/application objects.
    QObject::disconnect(&watcher,nullptr,&window,nullptr);
    QObject::disconnect(&exportWatcher,nullptr,&window,nullptr);
    watcher.waitForFinished();
    exportWatcher.waitForFinished();
    return result;
}
