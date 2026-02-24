# SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
# SPDX-License-Identifier: GPL-3.0-or-later

#=============================================================================
# SYMBOLIC LINKS TO TEST RESOURCES
#=============================================================================
# Create symlinks to Python convergence test script and parameter file
dune_symlink_to_source_files(FILES "convergencetest.py")
dune_symlink_to_source_files(FILES "params.input")

#=============================================================================
# TEST 1: Face-Centered Staggered (FCSTAG) Discretization
#=============================================================================
# Momentum: velocity at face centers (staggered)
# Mass: pressure at cell centers (cell-centered TPFA)
# Uses the default discretization from properties.hh
dumux_add_test(NAME test_ff_navierstokes_sincos_staggered
              SOURCES main.cc
              LABELS freeflow
              TIMEOUT 3600cd
              CMAKE_GUARD HAVE_UMFPACK
              COMPILE_DEFINITIONS LINEARSOLVER=UMFPackIstlSolver<SeqLinearSolverTraits,LinearAlgebraTraitsFromAssembler<Assembler>>
              COMMAND ./convergencetest.py
              CMD_ARGS test_ff_navierstokes_sincos_staggered params.input
              -Grid.UpperRight "6.28 6.28"
              -Grid.Cells "150 150"
              -Problem.Name test_ff_navierstokes_sincos_staggered
              -Problem.PrintConvergenceTestFile true
              -Problem.IsStationary true
              -Component.LiquidKinematicViscosity 0.001)

#=============================================================================
# TEST 2: PQ1Bubble (CVFE) Discretization
#=============================================================================
dumux_add_test(NAME test_ff_navierstokes_sincos_cvfe
              SOURCES main.cc
              LABELS freeflow
              TIMEOUT 3600
              CMAKE_GUARD HAVE_UMFPACK
              COMPILE_DEFINITIONS LINEARSOLVER=UMFPackIstlSolver<SeqLinearSolverTraits,LinearAlgebraTraitsFromAssembler<Assembler>>
              COMPILE_DEFINITIONS MOMENTUM_DISCRETIZATION_MODEL=PQ1BubbleModel
              COMPILE_DEFINITIONS NAVIER_STOKES_MODEL=NavierStokesMomentumCVFE
              COMPILE_DEFINITIONS MASS_DISCRETIZATION_MODEL=BoxModel
              COMMAND ./convergencetest.py
              CMD_ARGS test_ff_navierstokes_sincos_cvfe params.input
              -Grid.UpperRight "6.28 6.28"
              -Grid.Cells "150 150"
              -Problem.Name test_ff_navierstokes_sincos_cvfe
              -Problem.PrintConvergenceTestFile true
              -Problem.IsStationary true
              -Component.LiquidKinematicViscosity 0.001)

#=============================================================================
# TEST 3: Face-Centered Diamond (FCDIAMOND) Discretization
#=============================================================================
# Higher-order discretization for improved accuracy
dumux_add_test(NAME test_ff_navierstokes_sincos_fcdiamond
              SOURCES main.cc
              LABELS freeflow
              TIMEOUT 3600
              CMAKE_GUARD HAVE_UMFPACK
              COMPILE_DEFINITIONS LINEARSOLVER=UMFPackIstlSolver<SeqLinearSolverTraits,LinearAlgebraTraitsFromAssembler<Assembler>>
              COMPILE_DEFINITIONS MOMENTUM_DISCRETIZATION_MODEL=FaceCenteredDiamondModel
              COMPILE_DEFINITIONS NAVIER_STOKES_MODEL=NavierStokesMomentumCVFE
              COMPILE_DEFINITIONS MASS_DISCRETIZATION_MODEL=CCTpfaModel
              COMMAND ./convergencetest.py
              CMD_ARGS test_ff_navierstokes_sincos_fcdiamond params.input
              -Grid.UpperRight "6.28 6.28"
              -Grid.Cells "150 150"
              -Problem.Name test_ff_navierstokes_sincos_fcdiamond
              -Problem.PrintConvergenceTestFile true
              -Problem.IsStationary true
              -Component.LiquidKinematicViscosity 0.001)

#=============================================================================
# TEST 4: Box (Conforming CVFE) Discretization
#=============================================================================
dumux_add_test(NAME test_ff_navierstokes_sincos_box
              SOURCES main.cc
              LABELS freeflow
              TIMEOUT 3600
              CMAKE_GUARD HAVE_UMFPACK
              COMPILE_DEFINITIONS LINEARSOLVER=UMFPackIstlSolver<SeqLinearSolverTraits,LinearAlgebraTraitsFromAssembler<Assembler>>
              COMPILE_DEFINITIONS MOMENTUM_DISCRETIZATION_MODEL=BoxModel
              COMPILE_DEFINITIONS NAVIER_STOKES_MODEL=NavierStokesMomentumCVFE
              COMPILE_DEFINITIONS MASS_DISCRETIZATION_MODEL=BoxModel
              COMMAND ./convergencetest.py
              CMD_ARGS test_ff_navierstokes_sincos_box params.input
              -Grid.UpperRight "6.28 6.28"
              -Grid.Cells "150 150"
              -Problem.Name test_ff_navierstokes_sincos_box
              -Problem.PrintConvergenceTestFile true
              -Problem.IsStationary true
              -Component.LiquidKinematicViscosity 0.001)