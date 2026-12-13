#pragma once

#include "CaseProject.h"
#include "SolverProcess.h"

#include <QElapsedTimer>
#include <QMainWindow>
#include <QStringList>
#include <QVector>
#include <optional>

class QComboBox;
class QPlainTextEdit;
class QLabel;
class QCheckBox;
class QGroupBox;
class QPushButton;
class QTabWidget;
class QListWidget;
class QTreeWidget;
class QSlider;
class QTableWidget;
class QTimer;
class VtkViewWidget;
class ParamPanel;
class MonitorPlotWidget;

class MainWindow : public QMainWindow {
    Q_OBJECT
public:
    explicit MainWindow(QWidget *parent = nullptr);

private slots:
    void openCase();
    void onExampleChanged(int index);
    void onValidationChanged(int index);
    void checkInputs();
    void runRelax();
    void runSolve();
    void stopSolver();
    void openSecondaryDevDialog();
    void pickExistingCheckpoint();
    void openOutputDir();
    void openInParaView();
    void loadStlInView(); // also accepts STEP/IGES via ophelie-cad-import → STL
    void loadVtpInView();
    void saveCaseJson();
    void updateBodiesHint();
    void rebuildRelaxBodyOptions();
    void updateMonitorIdle();
    void refreshResultsList();
    void onResultSeriesChanged(int index);
    void onResultFrameChanged(int index);
    void loadSelectedResultFrame(bool resetCam);
    void refreshMonitorCsv();
    void onMonitorFileChanged(int index);
    void onMonitorYColumnChanged(int index);
    void parseMonitorFromLogLine(const QString &line);
    void tickWallClock();
    QStringList resultSearchDirs() const;
    QStringList monitorCsvCandidates() const;

private:
    void refreshInfo();
    void appendLog(const QString &line);
    void setBusy(bool busy);
    void focusMonitorLog();
    void syncParamsToProject();
    void updateActionButtonLabels();
    QString selectedBodiesCsv() const;
    QStringList relaxArgsForCurrent() const;
    QStringList runArgsForCurrent() const;
    QStringList solverEnvForCurrent() const;
    QString workingDirForExe(const QString &exe) const;
    QString resolveGeometryPath(const QString &fileName) const;
    QString resolveRunExe() const;
    QString resolveParaViewExe(bool promptIfMissing);
    QString cadImportToolPath() const;
    bool convertCadToStl(const QString &cadPath, const QString &stlOutPath, const QString &reportPath,
                         QString *error) const;
    QString runOutputDir() const;
    void loadParticleVtpsFromOutputs();
    void harvestValidationPostFrames();
    void onSolverFinished(int code);
    void placeVtkInHost(QWidget *host);
    void onWorkflowPageChanged(int index);
    void showPreprocessView(int mode); // 0=geometry, 1=particles
    void writeResultsIndex(int exitCode, bool cancelled);
    void updateParametricCruciblePreview();
    void updatePaddleHeightPreview();
    void loadValidationExample(const QString &folderId);
    bool isValidationProject() const;
    void syncValidationUiLocked();
    QString formatProbeTemperatureSummary(const QString &runDir) const;
    QString coldcrucibleSolverPath() const;
    QStringList runsSearchRoots() const;
    bool stageRestartFilesForStep(int step, const QString &destRestartDir, QString *error) const;
    bool stageTeam7Inputs(QString *error) const;
    bool ensureFzgReloadReady(QString *error) const;
    void appendRunEvent(const QJsonObject &event);
    void clearStepHistory();
    void configureStepHistoryColumns(); // stirring vs NC column set
    void setStepLiveStatus(const QString &text);
    void appendStepHistoryRow(const QStringList &cols); // matches current headers
    void appendStepHistoryRow(const QString &physTime, const QString &step, const QString &umaxOrDt,
                              const QString &note = QString()); // legacy wrapper
    QString lastNumericalAbort_;
    double lastStepHistoryPhys_ = -1.0;
    double stepHistoryIntervalHint_ = 0.0; // from「输出间隔」; used to ensure interval samples
    qint64 lastAdvStep_ = -1;

    QString examplesRoot_;
    QString defaultBuildRoot_;
    QString repoRoot_;
    std::optional<CaseProject> project_;
    QString lastStage_;
    bool lastRelaxedPaddleZValid_ = false;
    double lastRelaxedPaddleZM_ = 0.0;

    QComboBox *exampleCombo_ = nullptr;
    QComboBox *validationCombo_ = nullptr;
    QComboBox *deviceComboTop_ = nullptr;
    QTabWidget *workflowTabs_ = nullptr;
    QWidget *preViewHost_ = nullptr;
    QWidget *runViewHost_ = nullptr;
    QWidget *postViewHost_ = nullptr;
    QTabBar *preViewTabBar_ = nullptr;
    QCheckBox *stirCheck_ = nullptr;
    QGroupBox *relaxBodyBox_ = nullptr;
    QCheckBox *relaxMeltCheck_ = nullptr;
    QCheckBox *relaxRotorCheck_ = nullptr;
    QCheckBox *relaxWallCheck_ = nullptr;
    QLabel *relaxNote_ = nullptr;
    QLabel *bodiesHint_ = nullptr;
    QLabel *monitorPhysTime_ = nullptr;
    QLabel *monitorStep_ = nullptr;
    QLabel *monitorDt_ = nullptr;
    QLabel *monitorSolidDt_ = nullptr; // stirring only; hidden for NC
    QLabel *monitorUmax_ = nullptr;
    QLabel *monitorWall_ = nullptr;
    QLabel *stepLiveLine_ = nullptr; // latest terminal-like progress line
    QLabel *stepHistoryHint_ = nullptr;
    QTableWidget *stepHistoryTable_ = nullptr;
    QPlainTextEdit *info_ = nullptr;
    QPlainTextEdit *log_ = nullptr;
    QPlainTextEdit *residLog_ = nullptr;
    MonitorPlotWidget *monitorPlot_ = nullptr;
    QComboBox *monitorFileCombo_ = nullptr;
    QComboBox *monitorYCombo_ = nullptr;
    QTreeWidget *resultsTree_ = nullptr;
    QComboBox *resultsSeriesCombo_ = nullptr;
    QSlider *resultsFrameSlider_ = nullptr;
    QLabel *resultsFrameLabel_ = nullptr;
    QPushButton *btnResultPrev_ = nullptr;
    QPushButton *btnResultNext_ = nullptr;
    QVector<QStringList> resultSeriesFrames_; // parallel to combo entries: absolute paths ordered by frame
    QTabWidget *monitorTabs_ = nullptr;
    VtkViewWidget *vtkView_ = nullptr;
    ParamPanel *paramPanel_ = nullptr;
    SolverProcess *solver_ = nullptr;
    QPushButton *btnRelax_ = nullptr;
    QPushButton *btnRun_ = nullptr;
    QPushButton *btnStop_ = nullptr;
    QPushButton *btnClip_ = nullptr;
    QPushButton *btnImportStl_ = nullptr;
    QPushButton *btnParaView_ = nullptr;
    QTimer *wallClockTimer_ = nullptr;
    QElapsedTimer solveWallTimer_;
};
