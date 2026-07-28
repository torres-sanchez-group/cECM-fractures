#pragma once
#include <algorithm>
#include <iostream>
#include <vector>

#include "hl_DistributedMesh.h"
#include "hl_DOFsHandler.h"
#include "hl_FillStructure.h"
#include "hl_HiPerProblem.h"
#include "hl_Integration.h"
#include "hl_MeshLoader.h"
#include "hl_SurfLagrParam.h"

#include "ad.h"


/// Bulk hyperelastic energy used by the element fillings.
enum class Material {Neohookean, Ogden, Gent};

/// Simulation parameters, their defaults and the command-line/config-file names.
struct Params
{
    enum RealParameters
    {
        lame1,           ///< Elastic lame 1
        lame2,           ///< Elastic lame 2
        Jm,              ///< Gent model parameter
        glock,           ///< Gent lock-up stiffness, as a fraction of lame1
        regL,            ///< Regularization length of the |grad0 I1|^2 gradient term
        Ic,              ///< Critical value of I1 at which the softening switch turns on
        IcNoise,         ///< Amplitude of the noise on Ic to trigger instabilities
        eps,             ///< Width of the phi(I1) softening switch
        gMin,            ///< Damage: floor of the degradation function g(d)
        viscosity,       ///< Viscosity
        maxTime,         ///< Maximum simulation time
        time,            ///< Current simulation time
        deltaT,          ///< Time step
        thickness,       ///< Radial thickness of the annulus
        meshH,           ///< Target element size of the generated mesh
        stretchSpeed,    ///< Rate of the applied load, |dlambda/dt|
        maxStretch,      ///< Cap on the applied stretch
        stretchRatio,    ///< Applied stretch of the current step, written by the app
        relaxTol,        ///< ViscousEnergy/|RayleighianElastic| threshold to accept a load step
        bucklingTol,     ///< Border excess-length floor, L_def/L_smooth-1, below which no onset is flagged
        bucklingGrowth,  ///< Relative jump that flags the buckling onset (snap)
        kappaD,          ///< Damage: elastic energy release rate, kappa in the paper
        lenshD,          ///< Damage: fracture sharpness / gradient length scale, l in the paper
        lambdaD,         ///< Damage: relaxation coefficient penalizing |d-d0| between steps
        penaltyRehealD,  ///< Damage: penalty enforcing irreversibility (d cannot heal past dmin)
        critEnergyD,     ///< Damage: critical energy for the phase field, w_crit in the paper
        ogdenW1,         ///< Ogden: share of shear modulus in the alpha=2 (neo-Hookean-like) term
        ogdenW2,         ///< Ogden: share of shear modulus in the alpha=4 (strain-stiffening) term
    };

    enum IntParameters
    {
        step,              ///< Current step
        outEvery,          ///< Output every n steps
        solMaxIters,       ///< Maximum number of iterations for the solver
        maxRelaxIters,     ///< Safety cap on viscous-relaxation solves per load step
        postBucklingSteps, ///< Extra load steps to run after the buckling onset before stopping
    };

    enum StringParameters
    {
        prefix,          ///< Prefix for the output files
        materialModel,   ///< Bulk energy: "Neohookean", "Ogden" or "Gent"
    };

    enum BoolParameters
    {
        outputDebug,     ///< Output debug information
    };

    HL_PARAMETER_LIST DefaultValues
    {
        {"lame1", 1.0},
        {"lame2", 1000.0},
        {"Jm", 100.0},
        {"glock", 0.01},
        {"regL", 0.005},
        {"Ic", 2.8},
        {"IcNoise", 0.03},
        {"eps", 0.10},
        {"maxTime", 3.0},
        {"viscosity", 0.01},
        {"time", 0.0},
        {"deltaT", 1e-3},
        {"step", 0},
        {"outEvery", 1},
        {"solMaxIters", 100},
        {"prefix", "ring"},
        {"materialModel", "Neohookean", {"Neohookean", "Ogden", "Gent"}},
        {"thickness", 0.20},
        {"meshH", 0.005},
        {"relaxTol", 1e-4},
        {"bucklingTol", 1e-3},
        {"bucklingGrowth", 3.0},
        {"kappaD", 0.1},
        {"lenshD", 0.05},
        {"lambdaD", 1.0},
        {"gMin", 1e-2},
        {"penaltyRehealD", 2.0e3},
        {"critEnergyD", 0.16},
        {"ogdenW1", 0.45},
        {"ogdenW2", 0.5},
        {"maxRelaxIters", 150},
        {"postBucklingSteps", 4},
        {"stretchSpeed", 1.0},
        {"maxStretch", 2.0},
        {"stretchRatio", 1.0},
        {"outputDebug", false}
    };
};

/**
 * @brief Element function of the hyperelastic ring model: bulk energy with an optional algebraic
 *        phi(I1) softening switch, assembled by autodiff.
 * @tparam mat Bulk energy: Neohookean, Gent or Ogden.
 * @tparam regularization Adds the |grad0 I1|^2 gradient term.
 * @tparam soften Enables the phi(I1) softening switch.
 * @param fillStr This structure is used by hiperlife to communicate information in and out from the element function.
 */
template<Material mat, bool regularization, bool soften> void MechanicalFractureModelElementFillingSofteningAutodiff(hiperlife::FillStructure& fillStr)
{
    using namespace std;
    using namespace hiperlife;
    using namespace autodiff;
    using ttl::tensor, ttl::wrapper;
    using ttl::all, ttl::range;
    using ttl::index::I, ttl::index::K;
    using ttl::index::a, ttl::index::b, ttl::index::c, ttl::index::e;
    using ttl::index::α;

    SubFillStructure& subFill = fillStr["dofHand"];

    const int pDim    = subFill.pDim;
    const int numDOFs = subFill.numDOFs;
    const int numAuxF = subFill.numAuxF;
    const int eNN = subFill.eNN;

    wrapper<double,2> nborDOFs0(subFill.nborDOFs0.data(),eNN,numDOFs);
    wrapper<double,2> nborAuxF(subFill.nborAuxF.data(),eNN, numAuxF);
    wrapper<double,2>  Dbfs(subFill.nborBFsDers(1),eNN,pDim);
    wrapper<double,3> DDbf(subFill.nborBFsHess(),eNN,pDim,pDim);

    // Geometrical quantities in the reference configuration
    tensor<double,2> nborCoordsR = nborAuxF(all,range(0,pDim-1));
    tensor<double,2> DxR =  Dbfs.T() * nborCoordsR;
    tensor<double,2> metricR = DxR * DxR.T();
    double jacR = sqrt(metricR.det());
    tensor<double,2> imetricR = metricR.inv();

    tensor<double,2> nborCoordsR_stretch = nborAuxF(all,range(2,3));
    const double lame1 = fillStr.getRealParameter(Params::lame1);
    const double lame2 = fillStr.getRealParameter(Params::lame2);
    const double Ic = subFill.dhandDHand->elemAuxF->getValue("NoisyIc", subFill.elemID, IndexType::Global);
    const double eps = fillStr.getRealParameter(Params::eps);
    const double Δt   = fillStr.getRealParameter(Params::deltaT);
    tensor<double,3> DDxR     = DDbf(I,a,b) * nborCoordsR(I,α);                 // ∂²X_α/∂ξ_a∂ξ_b
    tensor<double,3> dmetricR = DDxR(a,b,α)*DxR(c,α) + DxR(b,α)*DDxR(a,c,α);   // sum over α


    const double viscCoeff = fillStr.getRealParameter(Params::viscosity);
    tensor<double,2>  Dx0 =  Dbfs.T() * (nborCoordsR_stretch+nborDOFs0);
    double jac0 = Dx0.det();
    tensor<double,2> metric0 = Dx0 * Dx0.T();
    tensor<double,2> imetric0 = metric0.inv();

    const double regL = fillStr.getRealParameter(Params::regL);
    const double absD2w = lame1 / (2.0 * eps); // softening curvature magnitude (switch-center anchor)
    const double greg   = regL * regL * absD2w;  // gradient coefficient

    const double Jm = fillStr.getRealParameter(Params::Jm);
    const double glock = fillStr.getRealParameter(Params::glock) * lame1;


    auto energy = [&](std::vector<dual2nd> dual_nborDOFs_vec) -> dual2nd
    {
        wrapper<dual2nd, 2> dual_nborDOFs(dual_nborDOFs_vec.data(), eNN, numDOFs);
        tensor<dual2nd,2> Dx =  Dbfs.T() * (nborCoordsR_stretch+dual_nborDOFs);
        tensor<dual2nd,3> DDx = DDbf(I,a,b) * (nborCoordsR_stretch+dual_nborDOFs)(I,α);

        tensor<dual2nd,2> metric = Dx * Dx.T();
        tensor<dual2nd,3> dmetric = DDx(a,b,α)*Dx(c,α) + Dx(b,α)*DDx(a,c,α);   // sum over α

        /// Elastic energy SM Eq. 3
        const dual2nd jac = sqrt(metric.det());
        const dual2nd J = jac/jacR;
        const dual2nd I1 = imetricR(a,b) * metric(a,b);

        dual2nd phi = 1.0;
        if constexpr (soften) {
            const dual2nd x = I1 - Ic;
            dual2nd H;
            if (val(x) >= 0.0) { const dual2nd e = exp(-x / eps); H = 1.0 / (1.0 + e); }
            else               { const dual2nd e = exp( x / eps); H = e / (1.0 + e); }
            phi = 1.0- H;
        }

        dual2nd elastic_energy{};
        if constexpr (mat == Material::Neohookean)
        {
            elastic_energy = phi * lame1 * (I1 - pDim - 2.0 * log(J)) + lame2 * (J-1.)*(J-1.);
        }
        else if constexpr (mat == Material::Gent) {
            const dual2nd elastic_energy_neoh = phi * lame1 * (I1 - pDim - 2.0 * log(J)) + lame2 * (J-1.)*(J-1.);

            /// Gent lock-up term: re-hardening as I1 - pDim approaches Jm
            const dual2nd lock_arg = 1.0 - (I1 - pDim) / Jm;          // -> 0+ at lock-up
            const dual2nd W_lock   = -0.5 * glock * Jm * log(lock_arg);
            elastic_energy = elastic_energy_neoh + W_lock;
        }
        else if constexpr (mat == Material::Ogden)
        {
            // Same even-exponent (alpha={2,4,-2}) construction as the Ogden branch in
            // MechanicalFractureModelElementFillingDamageAutodiff, gated by phi(I1) the
            // same way Neohookean/Gent are above (w1=1,w2=0 reproduces Neohookean exactly).
            const double w1 = fillStr.getRealParameter(Params::ogdenW1);
            const double w2 = fillStr.getRealParameter(Params::ogdenW2);
            const double w3 = 1.0 - w1 - w2;              // alpha = {2, 4, -2}

            const double mu1 =  2.0 * w1 * lame1;
            const double mu2 =        w2 * lame1;
            const double mu3 = -2.0 * w3 * lame1;

            const dual2nd J2 = J * J;
            const dual2nd p2  = I1;
            const dual2nd p4  = I1 * I1 - 2.0 * J2;
            const dual2nd pm2 = I1 / J2;

            const dual2nd devTerms = (mu1 /  2.0) * (p2  - pDim)
                                    + (mu2 /  4.0) * (p4  - pDim)
                                    + (mu3 / -2.0) * (pm2 - pDim);

            const double muSum = mu1 + mu2 + mu3;
            elastic_energy = phi * (devTerms - muSum * log(J)) + lame2 * (J-1.)*(J-1.);
        }


        dual2nd E_reg{};
        if constexpr (regularization)
        {
            // Full ∂_ξc I1 (product rule on I1 = imetricR : metric)
            tensor<dual2nd,1> gI1 = imetricR(a,b) * dmetric(c,a,b)
                                    - imetricR(a,K) * dmetricR(c,K,e) * imetricR(e,b) * metric(a,b);
            const dual2nd gradnorm = imetricR(c,b) * gI1(c) * gI1(b);   // |∇0 I1|^2
            E_reg = 0.5 * greg * gradnorm;
        }

        tensor<dual2nd,2> rodt = (metric - metric0);
        tensor<dual2nd,2> rodt_C0C0 = imetric0 * rodt * imetric0;
        dual2nd E_visc = jac0 * viscCoeff * rodt(a,b) * rodt_C0C0(a,b) * 0.5 / Δt;

        return jacR * (elastic_energy + E_reg) + E_visc;
    };

    int nVars = eNN * numDOFs;

    std::vector<dual2nd> dual_nborDOFs(eNN*numDOFs);
    for (int ii = 0; ii < nVars; ii++)
        dual_nborDOFs[ii] = subFill.nborDOFs[ii];

    dual2nd rayleighian{};
    hessian(energy, wrt(dual_nborDOFs), at(dual_nborDOFs), rayleighian, fillStr.Bk(0), fillStr.Ak(0, 0));

    wrapper<double, 2> nborDOFs(subFill.nborDOFs.data(), eNN, numDOFs);
    tensor<double,2> Dx =  Dbfs.T() * (nborCoordsR_stretch+nborDOFs);
    double jac = Dx.det();
    tensor<double,2> metric = Dx * Dx.T();
    const double J = abs(jac/jacR);
    const double I1 = imetricR(a,b) * metric(a,b);

    const double x = I1 - Ic;
    double H;
    if (val(x) >= 0.0) { const double e = exp(-x / eps); H = 1.0 / (1.0 + e); }
    else               { const double e = exp( x / eps); H = e / (1.0 + e); }
    const double phi = 1.0- H;

    tensor<double,2> rodt = metric - metric0;
    tensor<double,2> rodt_C0C0 = imetric0 * rodt * imetric0;
    const double E_visc = jac0 * viscCoeff * rodt(a,b) * rodt_C0C0(a,b) * 0.5 / Δt;

    // Per-element average: divide by the number of Gauss points of the cubature in use.
    const auto nGP = static_cast<double>(subFill.cubaInfo.wSamples.size());
    fillStr.addToGlobalIntegral("Rayleighian", (double)rayleighian);
    fillStr.addToGlobalIntegral("RayleighianElastic", (double)rayleighian - E_visc);
    fillStr.addToGlobalIntegral("J", (double)(J)/subFill.wk_sample/nGP);
    fillStr.addToGlobalIntegral("Im2", (double)(I1)/subFill.wk_sample/nGP);
    fillStr.addToGlobalIntegral("phi", (double)(phi)/subFill.wk_sample/nGP);
    fillStr.addToGlobalIntegral("ViscousEnergy", E_visc);
}

/**
 * @brief Degradation potential function g(d) used by the damage phase field. Templated so it can
 *        be evaluated both on plain doubles (postprocessing) and on autodiff dual numbers
 *        (element filling), so no separate derivative functions are needed.
 * @tparam T Scalar type: double for postprocessing, an autodiff dual for element filling.
 * @param x damage value
 * @param s slope of the degradation potential
 * @return Degradation factor g(x).
 */
template<typename T> T fractureDegradation(const T& x, double s)
{
    T x2 = x*x;
    return x2/(x2 + s*(1.0-x)*(2.0-x));
}

/**
 * @brief Fracture model: same bulk hyperelastic energy as
 *        MechanicalFractureModelElementFillingSofteningAutodiff (Neohookean/Gent/Ogden, picked by
 *        @p mat), but instead of the algebraic phi(I1) softening switch it carries an actual
 *        damage phase field "d" (3rd DOF, alongside Ux, Uy). The energy adds:
 *          - degradation g(d) multiplying the elastic energy,
 *          - the Ginzburg-Landau surface potential kappaD*(1-d) + 0.5*gammaD*|grad0 d|^2,
 *          - the damage relaxation 0.5*lambdaD*(d-d0)^2,
 *          - the irreversibility penalty for d rising above its historical minimum "dmin".
 *        Requires the DOFsHandler to be built with dofHand->setDOFs({"Ux","Uy","d"}) and
 *        dofHand->setNodeAuxF({"xR","yR","xS","yS","dmin"})
 *        (see CreateInitialProblemRing2D with withDamage = true).
 * @tparam mat Bulk energy: Neohookean, Gent or Ogden.
 * @param fillStr This structure is used by hiperlife to communicate information in and out from the element function.
 */
template<Material mat> void MechanicalFractureModelElementFillingDamageAutodiff(hiperlife::FillStructure& fillStr)
{
    using namespace std;
    using namespace hiperlife;
    using namespace autodiff;
    using ttl::tensor, ttl::wrapper;
    using ttl::all, ttl::range;
    using ttl::index::I, ttl::index::K;
    using ttl::index::a, ttl::index::b;

    SubFillStructure& subFill = fillStr["dofHand"];

    const int pDim    = subFill.pDim;
    const int numDOFs = subFill.numDOFs;  // Ux, Uy, d
    const int numAuxF = subFill.numAuxF;  // xR, yR, xS, yS, dmin
    const int eNN = subFill.eNN;

    wrapper<double,2> nborDOFs0(subFill.nborDOFs0.data(),eNN,numDOFs);
    wrapper<double,2> nborAuxF(subFill.nborAuxF.data(),eNN, numAuxF);
    wrapper<double,1>   bfs(subFill.nborBFs(),eNN);
    wrapper<double,2>  Dbfs(subFill.nborBFsDers(1),eNN,pDim);

    // Geometrical quantities in the reference configuration
    tensor<double,2> nborCoordsR = nborAuxF(all,range(0,pDim-1));
    tensor<double,2> DxR =  Dbfs.T() * nborCoordsR;
    tensor<double,2> metricR = DxR * DxR.T();
    double jacR = sqrt(metricR.det());
    tensor<double,2> imetricR = metricR.inv();

    tensor<double,2> nborCoordsR_stretch = nborAuxF(all,range(2,3));
    const double lame1 = fillStr.getRealParameter(Params::lame1);
    const double lame2 = fillStr.getRealParameter(Params::lame2);

    tensor<double,2> Dx0 =  Dbfs.T() * (nborCoordsR_stretch+nborDOFs0(all,range(0,1)));
    tensor<double,2> metric0 = Dx0 * Dx0.T();
    double jac0 = sqrt(metric0.det());
    tensor<double,2> imetric0 = metric0.inv();
    const double viscCoeff = fillStr.getRealParameter(Params::viscosity);
    const double Δt = fillStr.getRealParameter(Params::deltaT);

    const double d0 = nborDOFs0(all,2) * bfs;                 // damage at the previous step
    const double damageMin = nborAuxF(all,4) * bfs;           // historical minimum of d (irreversibility)

    /// Parameters
    const double kappaD = fillStr.getRealParameter(Params::kappaD);
    const double critEnergyD = fillStr.getRealParameter(Params::critEnergyD);
    const double slope = kappaD / critEnergyD;                 // g'(1)
    const double lenshD = fillStr.getRealParameter(Params::lenshD);
    const double gammaD = 0.5 * kappaD * lenshD * lenshD;
    const double lambdaD = fillStr.getRealParameter(Params::lambdaD);
    const double penaltyRehealD = fillStr.getRealParameter(Params::penaltyRehealD);
    const double gMin = fillStr.getRealParameter(Params::gMin);

    auto energy = [&](std::vector<dual2nd> dual_nborDOFs_vec) -> dual2nd
    {
        wrapper<dual2nd,2> dualDOFs(dual_nborDOFs_vec.data(), eNN, numDOFs);
        tensor<dual2nd,2> Dx =  Dbfs.T() * (nborCoordsR_stretch+dualDOFs(all,range(0,1)));
        tensor<dual2nd,2> metric = Dx * Dx.T();
        const dual2nd jac = sqrt(metric.det());
        const dual2nd J = jac/jacR;
        const dual2nd I1 = imetricR(a,b) * metric(a,b);

        /// Damage fields
        const dual2nd damage = bfs(I) * dualDOFs(I,2);
        tensor<dual2nd,1> Dd = dualDOFs(I,2) * Dbfs(I,a);      // gradient of d w.r.t. reference coords
        const dual2nd gradDdSq = Dd(a) * imetricR(a,b) * Dd(b);

        /// Degradation function with minimum gMin
        const dual2nd g = gMin + (1.0 - gMin) * fractureDegradation(damage, slope);

        /// Elastic energy
        dual2nd elasticDev{}, elasticVol{};
        if constexpr (mat == Material::Neohookean)
        {
            elasticDev = lame1 * (I1 - pDim);
            elasticVol = -2.0 * lame1 * log(J) + lame2 * (J-1.)*(J-1.);
        }
        else if constexpr (mat == Material::Gent)
        {
            const double Jm = fillStr.getRealParameter(Params::Jm);
            const double glock = fillStr.getRealParameter(Params::glock) * lame1;
            const dual2nd lock_arg = 1.0 - (I1 - pDim) / Jm;
            const dual2nd W_lock   = -0.5 * glock * Jm * log(lock_arg);
            elasticDev = lame1 * (I1 - pDim) + W_lock;
            elasticVol = -2.0 * lame1 * log(J) + lame2 * (J-1.)*(J-1.);
        }
        else if constexpr (mat == Material::Ogden)
        {
            const double w1 = fillStr.getRealParameter(Params::ogdenW1);
            const double w2 = fillStr.getRealParameter(Params::ogdenW2);
            const double w3 = 1.0 - w1 - w2;              // alpha = {2, 4, -2}

            const double mu1 =  2.0 * w1 * lame1;
            const double mu2 =        w2 * lame1;
            const double mu3 = -2.0 * w3 * lame1;

            const dual2nd J2 = J * J;
            const dual2nd p2  = I1;
            const dual2nd p4  = I1 * I1 - 2.0 * J2;
            const dual2nd pm2 = I1 / J2;

            elasticDev = (mu1 /  2.0) * (p2  - pDim)
                         + (mu2 /  4.0) * (p4  - pDim)
                         + (mu3 / -2.0) * (pm2 - pDim);

            const double muSum = mu1 + mu2 + mu3;
            elasticVol = -muSum * log(J) + lame2 * (J-1.)*(J-1.);
        }
        dual2nd E_elastic = g * (elasticDev + elasticVol);

        /// Degradation potential
        dual2nd E_damageSurface = kappaD * (1.0 - damage) + 0.5 * gammaD * gradDdSq;

        /// Damage relaxation
        dual2nd E_damageRelax = 0.5 * lambdaD * (damage - d0) * (damage - d0);

        /// Damage irreversibility (weak enforcement, only active while healing)
        dual2nd E_reheal{};
        if (val(damage) > damageMin)
        {
            const dual2nd excess = damage - damageMin;
            E_reheal = penaltyRehealD * excess * excess * excess / 3.0;
        }

        tensor<dual2nd,2> rodt = (metric - metric0);
        tensor<dual2nd,2> rodt_C0C0 = imetric0 * rodt * imetric0;

        return jacR * (E_elastic + E_damageSurface + E_damageRelax + E_reheal);
    };

    int nVars = eNN * numDOFs;
    std::vector<dual2nd> dual_nborDOFs(nVars);
    for (int ii = 0; ii < nVars; ii++)
        dual_nborDOFs[ii] = subFill.nborDOFs[ii];

    dual2nd rayleighian{};
    hessian(energy, wrt(dual_nborDOFs), at(dual_nborDOFs), rayleighian, fillStr.Bk(0), fillStr.Ak(0, 0));

    /// Computation of global quantities, mainly for debugging and postprocessing
    fillStr.addToGlobalIntegral("Rayleighian", (double)rayleighian);
    fillStr.addToGlobalIntegral("RayleighianElastic", (double)rayleighian);

    wrapper<double,2> nborDOFs(subFill.nborDOFs.data(), eNN, numDOFs);
    tensor<double,2> Dx =  Dbfs.T() * (nborCoordsR_stretch+nborDOFs(all,range(0,1)));
    double jac = Dx.det();
    tensor<double,2> metric = Dx * Dx.T();
    const double J = jac/jacR;
    const double I1 = imetricR(a,b) * metric(a,b);

    const auto nGP = static_cast<double>(subFill.cubaInfo.wSamples.size());
    fillStr.addToGlobalIntegral("J", J/subFill.wk_sample/nGP);
    fillStr.addToGlobalIntegral("Im2", I1/subFill.wk_sample/nGP);
}

/**
 * @brief Sets the initial conditions for the degrees of freedom and auxiliary fields.
 * @param dofHand handler of the degrees of freedom
 * @param paramStr parameters of the model
 */
void setInitialConditions(const hiperlife::SmartPtr<hiperlife::DOFsHandler>& dofHand, const hiperlife::SmartPtr<hiperlife::ParamStructure>& paramStr);

/**
 * @brief Sets the stretched target coordinates (xS,yS) for the current load factor: an affine
 *        isotropic scaling of the reference about the origin, xS = stretchRatio*xR,
 *        yS = stretchRatio*yR. Ghosts are updated before returning.
 * @param dofHand handler of the degrees of freedom (with xR,yR,xS,yS node aux fields)
 * @param paramStr parameters of the model
 * @param stretchRatio current load factor (lambda)
 */
void setStretchedCoordinates(const hiperlife::SmartPtr<hiperlife::DOFsHandler>& dofHand, const hiperlife::SmartPtr<hiperlife::ParamStructure>& paramStr, double stretchRatio);
