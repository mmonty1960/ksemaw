/*Main author: Marco Montecchi
             ENEA (Italy)
             email: marco.montecchi@enea.it
Porting to Windows and advanced oscillators by
             Alberto Mittiga
             ENEA (Italy)
             email: alberto.mittiga@enea.it


kSEMAW is a workspace for the analysis of
Spectrophotometric (SP), Ellipsometric (ELI) and
Photothermal Deflection Spectroscopy (PDS) measurements


   Copyright (C) 2022  Marco Montecchi

   This program is free software: you can redistribute it and/or modify
   it under the terms of the GNU General Public License as published by
   the Free Software Foundation, either version 3 of the License, or
   (at your option) any later version.

   This program is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   You should have received a copy of the GNU General Public License
   along with this program.  If not, see <https://www.gnu.org/licenses/>.
*/
#ifndef KSEMAWC_H
#define KSEMAWC_H

#include <complex>
#include <functional>
#include <qwt_plot.h>
#include <qwt_plot_curve.h>
#include <qwt_series_data.h>
#include <gsl/gsl_math.h>
#include <qwt_plot_picker.h>
#include <qwt_picker_machine.h>

#include "ui_ksemawc.h"
class QwtPlotZoomer;
class QwtPlotPicker;
class QwtPlotPanner;
class Plot;
class QPolygon;
using namespace std;

// ─── Contants ───────────────────────────────────────────────────────────────
static constexpr int N_MEAS           = 20;
static constexpr int N_LAYER_MAX      = 20;   // static widget rows / EXTRA-block format limit
static constexpr int N_LAYER_HARD_MAX = 99;   // absolute hard limit for pm/par arrays
static constexpr int N_CNK_USER_MAX   = 99;   // user materials 1..99
static constexpr int N_CNK_SPEC_START = 100;  // special media start index (100-103)
static constexpr int N_CNK_MAX        = 103;  // 1-99 user + 100-103 special
static constexpr int N_CNK_HARD_MAX   = 103;  // absolute hard limit for cnk/pmFe arrays
// Minimum roughness (nm) that activates the rough-interface model. Below it the
// double sub-layer is not built, so the 3*sigma thickness trim must not be applied
// either: the two thresholds have to stay the same value everywhere.
static constexpr double RUG_MIN       = 0.01;
// Permissive ceiling of the roughness spinboxes, used at creation and whenever the
// geometric limit does not apply (AdjRoughMax narrows it down per layer).
static constexpr double RG_SPINBOX_MAX = 1000.;
// Special input/output media. These rows moved 9-12 → 21-24 → 100-103 as the user-material
// range was widened; always address them through these names, never through a literal.
static constexpr int CNK_OUT_SF       = N_CNK_SPEC_START;     // 100: output (exit) medium, SF
static constexpr int CNK_IN_SF        = N_CNK_SPEC_START + 1; // 101: input medium, SF
static constexpr int CNK_IN_PDS       = N_CNK_SPEC_START + 2; // 102: input medium, PDS
static constexpr int CNK_IN_ELI       = N_CNK_SPEC_START + 3; // 103: input medium, ELI (all 4 angles)
// Input medium of a measurement kind (ikind: 1=SF, 2=PDS, 3-6=ELI_1..ELI_4).
static constexpr int cnkInputMedium(int ikind){
    return (ikind >= 3) ? CNK_IN_ELI : N_CNK_SPEC_START + ikind;
}
static constexpr int NSRC_MATREF1     = 8 + N_CNK_USER_MAX; // nSrc value for the "Material#1" source option (trailing combo item, after 0=const,1-7=Fit,8..106=nk)
static constexpr int N_CONV_ELI_BASE  = 8 + N_CNK_USER_MAX; // CONVER() dispatch code for ELI measures: base..base+7 (Delta/Psi x 4 angles). Lives ABOVE the file-nk range 8..7+N_CNK_USER_MAX so the two never collide. Transient in-memory dispatch index (computed from angle J, never persisted), NOT an nSrc value.
static constexpr int N_OSC_MAX        = 20;   // max oscillators
static constexpr int N_FIT_MAX        = 17;   // max fit-parameter rows in Data Analysis tab (== nparmax in IbridKernel: bounds pst[] so no stack overflow)
//static constexpr int N_GRAPHS = 16;

// ─── MeasureType ────────────────────────────────────────────────────────────
enum class MeasureType {
    None = 0,
    TransmittanceNormal,
    TransmittancePolarised,
    ReflectanceNormal,
    ReflectancePolarised,
    ReflectanceBack,
    Absorptance,
    Delta1, Psi1,
    Delta2, Psi2,
    Delta3, Psi3,
    Delta4, Psi4
};

// ─── MeasureData ────────────────────────────────────────────────────────────
struct MeasureData {
    MeasureType         type     = MeasureType::None;
    QString             filename;
    double              angle    = 0.0;
    std::vector<double> value;
    std::vector<double> error;

    bool isActive() const { return type != MeasureType::None; }
    bool isValid()  const { return isActive() && !filename.isEmpty() && !value.empty(); }
};

// ─── MeasureSet ─────────────────────────────────────────────────────────────
struct MeasureSet {
    std::vector<double>             lambda;
    std::vector<double>             driftBaseline;
    std::array<MeasureData, N_MEAS> measures;

    int  nPoints() const { return static_cast<int>(lambda.size()); }

    void resize(int Nwl){
        lambda.assign(Nwl, 0.0);
        driftBaseline.assign(Nwl, 0.0);
        for(auto& m : measures){
            m.value.assign(Nwl, 0.0);
            m.error.assign(Nwl, 0.0);
        }
    }
};

// ─── NkData ─────────────────────────────────────────────────────────────────
struct NkData {
    QString             filename;
    std::vector<double> n;
    std::vector<double> k;

    bool isLoaded() const { return !filename.isEmpty() && !n.empty(); }

    void resize(int Nwl){
        n.assign(Nwl, 0.0);
        k.assign(Nwl, 0.0);
    }
};

// ─── NkReference ────────────────────────────────────────────────────────────
struct NkReference {
    QString             filename;
    std::vector<double> lambda;
    std::vector<double> n;
    std::vector<double> k;
    std::vector<double> err_n;
    std::vector<double> err_k;

    bool isLoaded() const { return !filename.isEmpty() && !n.empty(); }
};

// ─── NkSolution ─────────────────────────────────────────────────────────────
struct NkSolution {
    std::vector<double> n;
    std::vector<double> k;

    void resize(int Nwl){
        n.assign(Nwl, 0.0);
        k.assign(Nwl, 0.0);
    }
};

// Results of Effective Medium Approximation
struct EmaResult {
    double n;   // refrative index effective
    double k;   // extinction coefficinet effective
};

// Results oscillators
struct FdispResult {
    double epsiR;  // real part of electrical permittivity
    double epsiI;  // imaginary part of electrical permittivity
    double sqn;    // n computed from complex electrical permittivity
    double sqk;    // k computed from electrical permittivity
};

// Absorptance of the layers for a plane wave from either medium, at one u = n_m*sin(theta_m)
// (see ksemawc::absorptanceBothSides). [side][pol]: side 0 = from the input medium (CNK_IN_SF),
// 1 = from the exit medium (CNK_OUT_SF); pol 0 = s, 1 = p. A[side][pol][j] belongs to layer j,
// A[..][..][0] to no layer. A side is valid when u < n of its medium: else no wave comes from it,
// and its R, T and A stay at 0.
struct LayerAbsBothSides {
    bool valid[2] = {false, false};
    double R[2][2] = {}, T[2][2] = {};
    std::vector<double> A[2][2];
};

// What ksemawc::emissionSpectrum computes, and how. The energies of the tail are those of the
// materials, E = 1240/lambda(nm) eV, as FDISP takes them.
struct EmissionSettings {
    int    layer = 1;       // the emitting layer, 1 = the first below the input medium
    double T     = 300.;    // K
    double V     = 0.;      // V: qV is the splitting of the quasi-Fermi levels in the layer
    double EU    = 0.015;   // eV, Urbach energy of the tail put on its material; 0 = the model as it is
    double Ej    = 0.;      // eV, where the tail starts; 0 = at the steepest point of the edge
    double tol   = 1.e-6;   // relative error of the integrals over u at each wavelength
    int    maxU  = 20000;   // u points per wavelength at most
    std::vector<double> angLambda; // nm: A(u) and dphi/du are kept at the wavelengths of ms.lambda nearest to these
    int    angN  = 1000;    // u points of either medium for them, in the middle of equal steps up to its n
    // The graph of PlotEmission, not used by the calculation: the y axis logarithmic, from the
    // decade above the highest point of the curves this many decades down, or linear from 0
    bool   logY    = true;
    int    decades = 8;
    // Called after each wavelength with the wavelengths done and all of them; false stops the
    // calculation. It is not a setting of the project: the [EMISSION] block does not keep it.
    std::function<bool(int,int)> progress;
};

// A(u) of the layer and the photons it emits per unit of u, at one wavelength. Index [m] is the
// medium as in EmissionResult, [p] the polarization, 0 = s. Summed on p and integrated over u,
// dphi gives phi of EmissionResult.
struct EmissionAngular {
    double lambda = 0.;             // nm, one of ms.lambda
    double nM[2]  = {0., 0.};       // n of the media
    std::vector<double> u[2];       // u = n sin(theta) in the medium: (q+1/2) n/angN, q = 0..angN-1
    std::vector<double> A[2][2];    // the absorptance of the layer for the light from the medium
    std::vector<double> dphi[2][2]; // photons s^-1 cm^-2 nm^-1 per unit of u, at V
};

// Index 0 of the arrays is the input medium (CNK_IN_SF, the front), 1 the exit medium (the back).
struct EmissionResult {
    bool ok = false;
    bool stopped = false;           // by EmissionSettings::progress
    QString error;                  // why nothing was computed
    std::vector<double> lambda;     // nm, the wavelengths of ms.lambda
    std::vector<double> I[2];       // sum on s and p of the integral of A u du over [0, n of the medium]
    std::vector<double> Ierr[2];    // the error Gauss-Kronrod estimates for I
    std::vector<double> phi[2];     // photons s^-1 cm^-2 nm^-1 emitted into the medium, at V
    std::vector<int>    nu;         // u points used at each wavelength
    double J0[2] = {0., 0.};        // A/cm^2, at V = 0
    double J[2]  = {0., 0.};        // A/cm^2, at V
    double eta   = 0.;              // J0[1]/J0[0]
    double J0gridErr[2] = {0., 0.}; // relative error of J0 from the grid, estimated by halving it
    double worstIerr = 0.;          // the largest Ierr/I where the error asked is relative, tol*I > 1e-15 n^2
    bool   tail   = false;          // a tail was put on the material of the layer
    bool   EjFine = false;          // the steepest point searched with FDISP every meV, else on ms.lambda
    double Ej = 0., kj = 0., alphaj = 0., slopej = 0.; // the join: eV, k, cm^-1, d ln(alpha)/dE of the model (1/eV)
    double tailSlopeMin = 0.;       // the least d ln(I)/dE on the red side where the emission is below 1% of its
                                    // peak and I keeps its relative error (1/eV)
    std::vector<QString> warnings;
    std::vector<EmissionAngular> ang; // at the wavelengths asked by EmissionSettings::angLambda, in the order of ms.lambda
};

// ─── v5.0: MaterialCNK ──────────────────────────────────────────────────────

struct MaterialCNK {
    double forceMode = 0.0;  // col 0: 0=none, 1=force n, 2=force k, 3=both
    double nSrc      = 0.0;  // col 1: 0=const, 1-7=oscillator, 8..7+N_CNK_USER_MAX (8..106)=nk file
    double nConst    = 1.0;  // col 2: n constant value
    double kConst    = 0.0;  // col 3: k constant value
    double emaSrc    = -1.0; // col 4: EMA 2nd-material source index (-1 = no EMA)
    double n2Const   = 1.0;  // col 5: n2 constant value for EMA component
    double k2Const   = 0.0;  // col 6: k2 constant value for EMA component
    double nForced   = 1.0;  // col 7: n value when forceMode & 1
    double kForced   = 0.0;  // col 8: k value when forceMode & 2

    double& col(int j){
        switch(j){
            case 0: return forceMode; case 1: return nSrc;
            case 2: return nConst;    case 3: return kConst;
            case 4: return emaSrc;    case 5: return n2Const;
            case 6: return k2Const;   case 7: return nForced;
            case 8: return kForced;   default: return forceMode;
        }
    }
    const double& col(int j) const { return const_cast<MaterialCNK*>(this)->col(j); }
};

// ─── v5.0: Stack / Layer ────────────────────────────────────────────────────

// error, globalCorr and fitIndex carry columns [2], [3] and [4] of the pm row unchanged
// (stackFromPm / stackToPm). In the pm convention those are the fit link, the ppm pointer
// and the fit error, a real number: fitIndex is a double so the error survives the trip.
// The fit writes them in the pm arrays only: stackFitColumnsFromPm copies them in before
// every stackToPm, so the Stack never puts back the values it was loaded with.
struct LayerParam {
    double value      = 0.0;
    double error      = 0.0;
    double globalCorr = 0.0;
    double fitIndex   = 0.0;
};

struct Layer {
    int        type          = 0;  // 0=bulk, 1=homo film, 2=inhomo film
    LayerParam thickness;
    LayerParam nGrad;
    LayerParam nCurv;
    LayerParam kGrad;
    LayerParam kCurv;
    LayerParam roughness;
    LayerParam slopeNGrad;
    LayerParam nonUniformity;
    LayerParam fEMA;           // EMA fraction (per-layer in v5; currently per-material)
    int        materialIndex  = 0;
    int        materialEMA    = 0;
    // Conformal growth on the layer below: the layer rides rigidly on the rough
    // interface it sits on, so it develops no roughness of its own (roughness is
    // forced to 0) and keeps a constant thickness, ds = D: it supplies no half
    // sub-layer on either side and gives up nothing (see roughnessProfile).
    bool       conformal      = false;
};

struct Stack {
    std::vector<Layer> layers;

    int  nLayers()    const { return static_cast<int>(layers.size()); }
    void addLayer()         { layers.emplace_back(); }
    void removeLayer(int j) { layers.erase(layers.begin() + j); }
    void moveUp(int j)      { if(j > 0)           std::swap(layers[j], layers[j-1]); }
    void moveDown(int j)    { if(j < nLayers()-1) std::swap(layers[j], layers[j+1]); }
};

namespace Ui{
class ksemawc;
}

class ksemawc : public QWidget//, private Ui::ksemawcDLG
{
    Q_OBJECT

private:
    MeasureSet              ms;
    std::vector<NkData>     nkMaterials;
    NkReference             nkRef;
    NkSolution              nkSol;
    Stack                   stack;
    QGridLayout*            m_layerGrid    = nullptr;
    int                     m_maxLayerRow  = N_LAYER_MAX;
    bool                    m_inAdjRoughMax = false; // AdjRoughMax re-entrancy guard
    QGridLayout*            m_fitGrid      = nullptr;
    int                     m_maxFitRow    = 17;
    QGridLayout*            m_cnkGrid      = nullptr;

    bool m_guiIsMuted = false; // setGuiMute is not active
    void setGuiMute(bool mute);
    bool eventFilter(QObject* obj, QEvent* event) override;
    void ensureLayerRow(int i);
    void fitWavelengthColumns();// the columns of lambda min and max in the Load Data tab as wide as 7 digits
    bool symmetricRearAllowed() const;// "Symmetric on 2nd face" needs a bulk as last layer
    void refreshSymmetricRear();
    void ensureFitRow(int j);
    void Setnk(int ifile);
    void Clrnk(int ifile);
    void updateMatenk(int, QString);
    void updateNkRows(int n);
    void updateMatRows(int n);
    void ReadSetting(QString);
    // The model behind the last absorption by layer (PlotAbsEL) and behind the last
    // simulation (CalcMis): saveSim saves expo/AbsEL.dat only when the two keys agree.
    QByteArray absModelKey();
    QByteArray m_absELKey, m_misSimKey;
    // The emission of a layer (PlotEmission): its settings, kept in the [EMISSION] block of the
    // project, which is written only when they are not the defaults
    EmissionSettings m_emission;
    void writeEmissionBlock(QTextStream& out);
    void readEmissionBlock(QTextStream& in);
    bool emissionDialog(EmissionSettings& s);
    QString writeEmissionFiles(const EmissionSettings& s,const EmissionResult& r);

    Ui::ksemawc *ui;

    static constexpr int N_GRAPHS = 16;
    QwtPlot*        m_graphs[N_GRAPHS + 1]={};   // index 1..16, [0] not used
    QwtPlotPicker*  m_pickers[N_GRAPHS + 1]={};  // idem

    void ensureGraph(int ic, int iRD);

    QwtPlotPicker* m_picker= nullptr;
    QwtPlotPicker* d_picker= nullptr;
    QwtPickerClickPointMachine* picker_m;

public:
    ksemawc(QWidget *parent=0);    
    QMap<QString, QComboBox*>      idToComboBox;
    QMap<QString, QCheckBox*>      idToCheckBox;
    QMap<QString, QLineEdit*>      idToLineEdit;
    QMap<QString, QDoubleSpinBox*> idToDoubleSpinBox;
    QMap<QString, QPushButton*>    idToPushButton;
    bool isGuiMuted() const { return m_guiIsMuted; }// To know the state of setGuiMute

public Q_SLOTS:
    void PLOTline1bar2(int iL1B2,int iRD,int iCol,int ic,int Ndata,double *Xp,double *Yp,double *ErrXp,double *ErrYp);
    void about();
    void LoadProject();
    void SaveProject();
    void LoadFilenk();
    void ClrFnk();
    void Clrfn();
    void SaveFnk();
    void SaveSetting(int iCall);
    void mDwUp(int iLayer, int Dw1UpM1);
    void callSetSample();
    void setSample();
    void listMeas();
    void pwTn ();
    void pwTp ();
    void pwRn ();
    void pwRp ();
    void pwR1 ();
    void pwApds ();
    void pwEj(int j);
    void pwSubEj(int j);
    void MCRange();
    void listOsc();
    void loadNKmodel();
    void saveNKmodel();
    void tabChanged();
    void setTabSim();
    void PanFitEnable();
    void PanFitPar();
    void PanFitChoice();
    void AdjTheta();
    void AdjRoughMax();
    void relaxRoughMax();
    void setConformal(int n, bool on);
    void RefreshModel();
    void SetModel(const int &);
    void closeEvent ( QCloseEvent * event );
    void PlotMENK();
    void PlotME();
    void PlotNK(int iRD);
    void Simula();
    void CalcMis(std::vector<std::vector<double>>& mc);
    void PlotAve();
    void PlotTexturized();
    void searchNK();
    void RefTrackG();
    void NumericalSearch();
    void FitN();
    void FitNK();
    void FitE1E2();
    void FitSelExpMeas();
    void IbridPlotFit();
    void IbridFit();
    void IbridOne();
    void setStop();
    void IbridOneStore();
    void IbridKernel(QString r);
    void ClearTempIbri();
    void StoreFitSet();
    void GoBest();
    void GoPrevious();
    void GoNext();
    void rangeWL();
    void refreshFitPar();
    void saveNKsim();
    void saveSim();
    void PlotAbsEL();
    void PlotEmission();
    void setOscN(int k);
    void manageLEwl();
    void setMat(int nM);
    void setEMA(int nM);
    void setRifMir();
    void SPADA();
    void CONVER(double *X,double *Y,int NDATI,int N1,int STEP,int I,int IUVIR);
    void selectNsol();
    void drawPolygon(QPointF pos);
    void setKindOsc(int N);
    void setFontDia();
    void msgErrLoad(QString where, QString fnERR);
    void setRangeEli();
    void readRangeEli();
    void reset();
    void SETVNK(int io,int J,double VNK[][3],int L,int Kcte);
    void COSVNK(double VNK[][3],int L);
    void ASSEMBLER(int iwl, int ikind, double teta, double vot[6][3]);
    void BUILDER(int iwl,int ikind,int ifst,int ncoe, std::complex<double> pq,double vosi[6][3]);
    std::vector<LayerAbsBothSides> absorptanceBothSides(int iwl,const std::vector<double>& u);
    EmissionResult emissionSpectrum(const EmissionSettings& s);
    int SOLVE(int imis,int iWL,double *Xp,double *Yp,double *ErrYp);
    double FMER(double k);
    static int FSEM(void *p, int m, int n, const double *x, double *fvec, int iflag);
    static int FRCK(void *p, int m, int n, const double *x, double *fvec, int iflag);
    double DELTAT(double k);
    double FindRoot(std::function<double(double)> f,double t,double dt,double dlim,double tol);
    static int FSQ(void *p, int m, int n, const double *x, double *fvec, int iflag);
private Q_SLOTS:

};

#endif