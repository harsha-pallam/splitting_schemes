// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup NavierStokesTests
 * \brief Test for the instationary staggered grid Navier-Stokes model
 *        with analytical solution ("sincos" manufactured solution).
 */

#include <config.h>

#include <ctime>
#include <iostream>
#include <type_traits>
#include <tuple>

#include <dune/common/parallel/mpihelper.hh> // MPI helper and comm
#include <dune/common/timer.hh>              // timing utilities

#include <dumux/common/initialize.hh>        // DuMux init
//#include <dumux/common/dumuxmessage.hh>      // start/stop messages
#include <dumux/common/parameters.hh>        // parameter handling
#include <dumux/common/properties.hh>        // type-tag properties

#include <dumux/io/grid/gridmanager_yasp.hh> // grid manager (Yasp, wrappers)
#include <dumux/io/vtkoutputmodule.hh>       // VTK output module

// linear algebra / solver traits and backends
#include <dumux/linear/seqsolverbackend.hh>
#include <dumux/linear/linearsolvertraits.hh>
#include <dumux/linear/linearalgebratraits.hh>
#include <dumux/linear/istlsolvers.hh>
#include <dumux/linear/istlsolverfactorybackend.hh>
#include <dumux/linear/seqsolverbackend.hh>

// multi-domain finite-volume assembler & Newton solver
//#include <dumux/multidomain/fvassembler.hh>
//#include <dumux/multidomain/traits.hh>
//#include <dumux/multidomain/newtonsolver.hh>
#include <dumux/assembly/fvassembler.hh>

#include <dumux/freeflow/navierstokes/momentum/velocityoutput.hh> // velocity adapter for VTK
#include <test/freeflow/navierstokes/analyticalsolutionvectors.hh> // analytical fields helper

#include <dumux/discretization/method.hh>

#include <dumux/nonlinear/newtonsolver.hh> // Nonlinear solvers (Newton)

#include "properties.hh" // maps TypeTags to concrete Grid/Problem/GridVariables types

// -----------------------------------------------------------------------------
// Utility: createSource
// -----------------------------------------------------------------------------
// This helper samples the analytic momentum source terms at cell centers
// and returns them as two arrays (sourceX, sourceY) for VTK output / inspection.
// It uses the Problem::sourceAtPos() function (which, for the manufactured
// solution, returns the exact RHS that makes the analytic field exact).
template<class MomentumProblem>
auto createSource(const MomentumProblem& momentumProblem)
{
    using Scalar = double;
    using Indices = typename MomentumProblem::Indices;

    const auto& gridGeometry = momentumProblem.gridGeometry();

    // source is an array with two vectors (one per velocity component)
    std::array<std::vector<Scalar>, 2> source;
    for (auto& component : source)
        component.resize(gridGeometry.gridView().size(0)); // number of elements

    // iterate over all elements in the leaf grid view and sample the center
    for (const auto& element : elements(gridGeometry.gridView()))
    {
        const auto& center = element.geometry().center();
        const auto eIdx = gridGeometry.elementMapper().index(element);
        auto sourceAtPosVal = momentumProblem.sourceAtPos(center);
        source[Indices::momentumXBalanceIdx][eIdx] = sourceAtPosVal[Indices::momentumXBalanceIdx];
        source[Indices::momentumYBalanceIdx][eIdx] = sourceAtPosVal[Indices::momentumYBalanceIdx];
    }

    return source;
}


// ============================================================================
// MAIN FUNCTION: Solves decoupled momentum and mass equations
// ============================================================================
int main(int argc, char** argv)
{
    using namespace Dumux;

    // define the type tag for this problem
    using MomentumTypeTag = Properties::TTag::SincosTestMomentum;
    using MassTypeTag = Properties::TTag::SincosTestMass;

    // maybe initialize MPI and/or multithreading backend
    initialize(argc, argv);
    const auto& mpiHelper = Dune::MPIHelper::instance();

    // print dumux start message
    if (mpiHelper.rank() == 0)
        //DumuxMessage::print(/*firstCall=*/true);

    // parse command line arguments and input file
    Parameters::init(argc, argv);

    // try to create a grid (from the given grid file or the input file)
    GridManager<GetPropType<MomentumTypeTag, Properties::Grid>> gridManager;
    gridManager.init();

    ////////////////////////////////////////////////////////////
    // run instationary non-linear problem on this grid
    ////////////////////////////////////////////////////////////

    // we compute on the leaf grid view
    const auto& leafGridView = gridManager.grid().leafGridView();

    // create the finite volume grid geometry
    using MomentumGridGeometry = GetPropType<MomentumTypeTag, Properties::GridGeometry>;
    using MassGridGeometry = GetPropType<MassTypeTag, Properties::GridGeometry>;

    // Create specialized grid geometries for momentum and mass using the shared basic geometry
    auto momentumGridGeometry = std::make_shared<MomentumGridGeometry>(leafGridView);
    auto massGridGeometry = std::make_shared<MassGridGeometry>(leafGridView);

    // The CouplingManager orchestrates indexing/coupling for multi-domain solves.
    using CouplingManager = GetPropType<MomentumTypeTag, Properties::CouplingManager>;
    auto couplingManager = std::make_shared<CouplingManager>();

    // get some time loop parameters
    using Scalar = GetPropType<MomentumTypeTag, Properties::Scalar>;
    const auto tEnd = getParam<Scalar>("TimeLoop.TEnd");            // final time
    const auto maxDt = getParam<Scalar>("TimeLoop.MaxTimeStepSize"); // maximum allowed dt
    auto dt = getParam<Scalar>("TimeLoop.DtInitial");               // initial dt

    // TimeLoop object manages stepping and adaptivity (used by assembler/solver)
    auto timeLoop = std::make_shared<TimeLoop<Scalar>>(0.0, dt, tEnd);
    timeLoop->setMaxTimeStepSize(maxDt);

    // the problem (initial and boundary conditions)
    using MomentumProblem = GetPropType<MomentumTypeTag, Properties::Problem>;
    using MassProblem = GetPropType<MassTypeTag, Properties::Problem>;
    auto momentumProblem = std::make_shared<MomentumProblem>(momentumGridGeometry, couplingManager);
    auto massProblem = std::make_shared<MassProblem>(massGridGeometry, couplingManager);

    // the solution vector
    constexpr auto momentumIdx = CouplingManager::freeFlowMomentumIndex;
    constexpr auto massIdx = CouplingManager::freeFlowMassIndex;
    using Traits = MultiDomainTraits<MomentumTypeTag, MassTypeTag>;
    using SolutionVector = typename Traits::SolutionVector;
    SolutionVector x;          // x[momentumIdx] = velocity DOFs, x[massIdx] = pressure DOFs
    momentumProblem->applyInitialSolution(x[momentumIdx]); // fill initial momentum DOFs
    massProblem->applyInitialSolution(x[massIdx]);         // fill initial mass DOFs
    auto xOld = x;            // xOld stores solution at previous time level (used for time discretization)

    // the grid variables
    using MomentumGridVariables = GetPropType<MomentumTypeTag, Properties::GridVariables>;
    using MassGridVariables = GetPropType<MassTypeTag, Properties::GridVariables>;
    auto momentumGridVariables = std::make_shared<MomentumGridVariables>(momentumProblem, momentumGridGeometry);
    auto massGridVariables = std::make_shared<MassGridVariables>(massProblem, massGridGeometry);

    // -----------------------------------------------------------------------------
    // Helper function to compute Divergence (sum of face fluxes / volume)
    // -----------------------------------------------------------------------------
    auto computeDivergence = [&](const auto& solMomentum)
    {
        std::vector<Scalar> divergence(massGridGeometry->numDofs(), 0.0);
        std::vector<Scalar> cvVolumes(massGridGeometry->numDofs(), 0.0);

        for (const auto& element : elements(massGridGeometry->gridView()))
        {
            auto fvGeometry = localView(*massGridGeometry);
            fvGeometry.bind(element);
            if constexpr (MassGridGeometry::discMethod == DiscretizationMethods::cctpfa)
            {
                for(const auto& scv : scvs(fvGeometry))
                    cvVolumes[scv.dofIndex()] += scv.volume();

                for (const auto& scvf : scvfs(fvGeometry))
                {
                    const auto& insideScv = fvGeometry.scv(scvf.insideScvIdx());
                    divergence[insideScv.dofIndex()] += massProblem->faceVelocity(element, fvGeometry, scvf) * scvf.unitOuterNormal() * scvf.area();
                }
            }
            else
            {
                for(const auto& scv : scvs(fvGeometry))
                    cvVolumes[scv.dofIndex()] += scv.volume();

                for (const auto& scvf : scvfs(fvGeometry))
                {
                    const auto& insideScv = fvGeometry.scv(scvf.insideScvIdx());
                    const auto flux = massProblem->faceVelocity(element, fvGeometry, scvf) * scvf.unitOuterNormal() * scvf.area();
                    divergence[insideScv.dofIndex()] += flux;

                    if(!scvf.boundary())
                    {
                        const auto& outsideScv = fvGeometry.scv(scvf.outsideScvIdx());
                        divergence[outsideScv.dofIndex()] -= flux;
                    }

                }
            }

        }
        for(std::size_t i = 0; i < divergence.size(); ++i)
                divergence[i] /= cvVolumes[i];
        return divergence;
    };

    // Initialize coupling manager with grid variables and solutions.
    // For time-dependent problems we pass xOld too.
    couplingManager->init(momentumProblem, massProblem,
                          std::make_tuple(momentumGridVariables, massGridVariables), x, xOld);

    // Initialize grid variable caches from current solutions (compute derived quantities)
    massGridVariables->init(x[massIdx]);
    momentumGridVariables->init(x[momentumIdx]);

    // initialize the vtk output module
    using IOFields = GetPropType<MassTypeTag, Properties::IOFields>;
    VtkOutputModule vtkWriter(*massGridVariables, x[massIdx], massProblem->name());
    IOFields::initOutputModule(vtkWriter); // Add model specific output fields
    vtkWriter.addVelocityOutput(std::make_shared<NavierStokesVelocityOutput<MassGridVariables>>());
    NavierStokesTest::AnalyticalSolutionVectors analyticalSolVectors(momentumProblem, massProblem);
    vtkWriter.addField(analyticalSolVectors.analyticalPressureSolution(), "pressureExact");
    vtkWriter.addField(analyticalSolVectors.analyticalVelocitySolution(), "velocityExact");
    const auto source = createSource(*momentumProblem);
    const auto& sourceX = source[MomentumProblem::Indices::momentumXBalanceIdx];
    const auto& sourceY = source[MomentumProblem::Indices::momentumYBalanceIdx];
    vtkWriter.addField(sourceX, "sourceX");
    vtkWriter.addField(sourceY, "sourceY");
    vtkWriter.write(0.0);

    // the assembler with time loop for instationary problem
    using AssemblerMomentum = FVAssembler<MomentumTypeTag, DiffMethod::numeric>;
    auto assemblerMomentum = std::make_shared<AssemblerMomentum>(
        momentumProblem,
        momentumGridGeometry,
        momentumGridVariables, timeLoop, xOld[momentumIdx]);
    using AssemblerMass = FVAssembler<MassTypeTag, DiffMethod::numeric>;
    auto assemblerMass = std::make_shared<AssemblerMass>(
        massProblem,
        massGridGeometry,
        massGridVariables, timeLoop, xOld[massIdx]);

    // the linear solver
    using LinearSolverMomentum = UMFPackIstlSolver<SeqLinearSolverTraits, LinearAlgebraTraitsFromAssembler<AssemblerMomentum>>;
    auto linearSolverMomentum = std::make_shared<LinearSolverMomentum>();

    using LinearSolverMass = UMFPackIstlSolver<SeqLinearSolverTraits, LinearAlgebraTraitsFromAssembler<AssemblerMass>>;
    auto linearSolverMass = std::make_shared<LinearSolverMass>();

    // the non-linear solver
    using NewtonSolverMomentum = Dumux::NewtonSolver<AssemblerMomentum, LinearSolverMomentum>;
    NewtonSolverMomentum nonLinearSolverMomentum(assemblerMomentum, linearSolverMomentum);

    using NewtonSolverMass = Dumux::NewtonSolver<AssemblerMass, LinearSolverMass>;
    NewtonSolverMass nonLinearSolverMass(assemblerMass, linearSolverMass);
    
    // --- Helper variables for the Splitting Scheme ---
    auto v_tilde_old = x[momentumIdx];
    auto v_hat_old = x[momentumIdx]; v_hat_old = 0.0;
    
    // This is the p_n the compiler is looking for
    std::vector<Scalar> p_n(massGridGeometry->numDofs());
    for (int i=0; i < p_n.size(); ++i) p_n[i] = x[massIdx][i][0];

    // -----------------------
    // Time loop with adaptive time stepping
    // -----------------------
    timeLoop->start();
    do
    {
        const Scalar dt = timeLoop->timeStepSize();
        momentumProblem->updateTime(timeLoop->time() + dt, dt);

        // ========================================================================
        // 1. PREDICTION STEP: Solve for v_tilde 
        // ========================================================================
        momentumProblem->setStep(MomentumProblem::Step::Prediction);
        momentumProblem->setPn(p_n);
        xOld[momentumIdx] = v_tilde_old; // Set v_tilde^n as the old solution
        nonLinearSolverMomentum.solve(x[momentumIdx], *timeLoop);
        auto v_tilde = x[momentumIdx];

        momentumGridVariables->update(x[momentumIdx]);

        // ========================================================================
        // 2. INTERMEDIATE PRESSURE: p_tilde 
        // ========================================================================
        auto div_v_tilde = computeDivergence(v_tilde);
        const Scalar r = getParam<Scalar>("Problem.PenaltyParameter");
        const Scalar mu = getParam<Scalar>("Component.LiquidDensity") * getParam<Scalar>("Component.LiquidKinematicViscosity");
        
        std::vector<Scalar> p_tilde(p_n.size());
        for (int i = 0; i < p_tilde.size(); ++i)
            p_tilde[i] = p_n[i] - r * mu * div_v_tilde[i];

        // ========================================================================
        // 3. CORRECTION STEP: Solve for v_hat using v_hat_old as "old" solution
        // ========================================================================
        x[momentumIdx] = v_hat_old;
        xOld[momentumIdx] = v_hat_old;  // v̂ⁿ as old solution
        momentumProblem->setStep(MomentumProblem::Step::Correction);
        momentumProblem->setDivVTilde(div_v_tilde);
        nonLinearSolverMomentum.solve(x[momentumIdx], *timeLoop);
        auto v_hat = x[momentumIdx];

        // ========================================================================
        // 4. VELOCITY UPDATE: v^(n+1) = v_tilde + v_hat
        // ========================================================================
        x[momentumIdx] = v_tilde;
        x[momentumIdx] += v_hat;

        momentumGridVariables->update(x[momentumIdx]);

        // ========================================================================
        // 5. PRESSURE UPDATE: p^(n+1) = p_tilde - (mu/eps)*div(v^(n+1))
        // ========================================================================
        auto div_v_next = computeDivergence(x[momentumIdx]);
        const Scalar eps = getParam<Scalar>("Problem.Epsilon");
        
        for (int i = 0; i < x[massIdx].size(); ++i)
        {
            p_n[i] = p_tilde[i] - (mu / eps) * div_v_next[i];
            x[massIdx][i][0] = p_n[i]; // Store in solution vector for output
        }

        // ========================================================================
        // 6. ADVANCE STATE for next iteration
        // ========================================================================
        v_tilde_old = x[momentumIdx];  // v^{n+1}
        v_hat_old = v_hat;

        // REFRESH CACHE: This ensures ParaView sees the final combined results
        momentumGridVariables->update(x[momentumIdx]);
        massGridVariables->update(x[massIdx]);

        // --- 6. ADVANCE TO NEXT TIME STEP ---
        // IMPORTANT: Don't reassign xOld = x; that breaks assembler references!
        // Instead, update element-wise to maintain the reference semantics
        //xOld[momentumIdx] = x[momentumIdx];
        xOld[massIdx] = x[massIdx];
        
        momentumGridVariables->advanceTimeStep();
        massGridVariables->advanceTimeStep();

        // advance the time loop to the next step
        timeLoop->advanceTimeStep();
        analyticalSolVectors.update(timeLoop->time());

        // write vtk output
        vtkWriter.write(timeLoop->time());

        // report statistics of this time step
        timeLoop->reportTimeStep();

        // set new dt as suggested by newton solver
        timeLoop->setTimeStepSize(nonLinearSolverMomentum.suggestTimeStepSize(timeLoop->timeStepSize()));

    } while (!timeLoop->finished());
    // -----------------------
    // STEP 16: Finalize: print parameters and DuMux message (rank 0 only)
    // -----------------------
    if (mpiHelper.rank() == 0)
    {
        Parameters::print();        // print all parameters used (useful for reproducibility)
        //DumuxMessage::print(/*firstCall=*/false);
    }

    return 0;
} // end main
