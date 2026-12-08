# This file is part of SWIFT.
# Copyright (c) 2015 schaller@strw.leidenuniv.nl.
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.

# Add the source directory and the non-standard paths to the included library headers to CFLAGS
AM_CFLAGS = -I$(top_srcdir)/src $(HDF5_CPPFLAGS) $(GSL_INCS) $(FFTW_INCS) $(NUMA_INCS) $(CHEALPIX_CFLAGS) $(GRACKLE_INCS) $(SUNDIALS_INCS) $(LUSTREAPI_INCS)

# Libraries every test needs on top of the SWIFT library itself
COMMON_LIBS = $(HDF5_LDFLAGS) $(HDF5_LIBS) $(FFTW_LIBS) $(NUMA_LIBS) $(TCMALLOC_LIBS) $(JEMALLOC_LIBS) $(TBBMALLOC_LIBS) $(GRACKLE_LIBS) $(GSL_LIBS) $(PROFILER_LIBS) $(CHEALPIX_LIBS)

if HAVECSDS
COMMON_LIBS += ../csds/src/.libs/libcsds_writer.a
endif

AM_LDFLAGS = ../src/.libs/libswiftsim.a $(COMMON_LIBS)

# List of programs and scripts to run in the test suite
TESTS = testGreetings testMaths testReading.sh testKernel testKernelAccuracy \
        testKernelLongGrav \
        testActivePair.sh test27cells.sh test27cellsPerturbed.sh testExp \
        testParser.sh test125cells.sh test125cellsPerturbed.sh test125cellsInactive.sh testFFT \
        testAdiabaticIndex testRandom testRandomSpacing testRandomPoisson testErfc \
        testPartitionSpaceToSpace \
        testThreadpool testDump testCSDS testInteractions.sh \
        testGravityDerivatives testPeriodicBC.sh testPeriodicBCPerturbed.sh \
        testPotentialSelf testPotentialPair testEOS testUtilities testSelectOutput.sh \
        testCbrt testCosmologyAccuracy testRandomCone testOutputList testFormat.sh \
        test27cellsStars.sh test27cellsStarsPerturbed.sh test27cellsHydroSinks.sh testHydroMPIrules \
        testSinkApertureRebuild testSinkFormationGasCompleteness testSinkOverlapCriteria \
        testSinkApertureEdgeRounding testSinkDriftFlags \
        testAtomic testGravitySpeed testMeshGravityRebuildCheck \
        testRadiationRebuildCheck testRadiationPairShift testRadiationHIIConeFrame \
        testRadiationHIIConeClaim testRadiationPacketSlotGeometry testGEARMechanicalWeights \
        testRadiationHIIPassGate testStarTimestepCaps \
        testIOOptionalFieldDefaultWidth \
        testNeutrinoCosmology.sh \
        testNeutrinoFermiDirac \
        testCoolingSplit \
        testLog testDistance testTimeline testSymmetricMatrix testHydroLinearGradients \
        testSymmetry testFuseConservation testFusePrepareForce testZoomInit.sh \
        testGetZoomIJKFunc.sh testZoomRegrid.sh testSpaceSplit testZoomVoidTree.sh \
        testZoomRadiationGrid testZoomGravityDown testZoomMeshGravity \
        testZoomMeshResolutionGuard testSortShiftBound testCompression \
        testSubsetRecursion testBoxWrapCellIndex testCellDxOutsideCheck \
        testForeignPairFlux testSymmetricMatrixDiagonalisation \
        testChemistryFluxAntisymmetry testChemistryFluxExchangeOnce \
        testChemistryPositivityLimiter testChemistryFluxInterval \
        testChemistryFluxStamp testChemistryInitialMetallicity testStatisticsKineticEnergy

# List of test programs to compile
check_PROGRAMS = testGreetings testReading testTimeIntegration testKernelLongGrav \
		 testActivePair test27cells test27cells_subset test125cells testParser \
         testKernel testKernelAccuracy testFFT testInteractions testMaths \
         testRandom testExp \
         testPartitionSpaceToSpace \
         testSymmetry testDistance testThreadpool testRandomSpacing testErfc \
         testAdiabaticIndex testRiemannExact testRiemannTRRS testRandomPoisson testRandomCone \
         testRiemannHLLC testDump testCSDS \
		 testPeriodicBC testGravityDerivatives testPotentialSelf testPotentialPair testEOS \
		 testUtilities testSelectOutput testCbrt testCosmologyAccuracy testOutputList \
		 test27cellsStars test27cellsStars_subset test27cellsHydroSinks testCooling testCoolingSplit testComovingCooling testFeedback \
		 testSinkApertureRebuild testSinkFormationGasCompleteness testSinkOverlapCriteria \
		 testSinkApertureEdgeRounding testSinkDriftFlags \
		 testHashmap testAtomic testHydroMPIrules testGravitySpeed testMeshGravityRebuildCheck \
		 testRadiationRebuildCheck testRadiationPairShift testRadiationHIIConeFrame \
		 testRadiationHIIConeClaim testRadiationPacketSlotGeometry testGEARMechanicalWeights \
		 testRadiationHIIPassGate testStarTimestepCaps \
		 testIOOptionalFieldDefaultWidth \
		 testNeutrinoCosmology \
		 testNeutrinoFermiDirac testLog testTimeline testSymmetricMatrixDiagonalisation \
		 testSymmetricMatrix testHydroLinearGradients testFuseConservation \
		 testFusePrepareForce testChemistryFluxAntisymmetry \
		 testZoomInit testGetZoomIJKFunc testZoomRegrid testSpaceSplit \
		 testZoomVoidTree testZoomRadiationGrid testZoomGravityDown testSortShiftBound \
		 testZoomMeshGravity testZoomMeshResolutionGuard testCompression \
		 testSubsetRecursion testBoxWrapCellIndex testCellDxOutsideCheck \
		 testForeignPairFlux testChemistryFluxExchangeOnce \
		 testChemistryPositivityLimiter testChemistryFluxInterval \
		 testChemistryFluxStamp testChemistryInitialMetallicity testStatisticsKineticEnergy

# Rebuild tests when SWIFT is updated.
$(check_PROGRAMS): ../src/.libs/libswiftsim.a

# Files written by the tests that are not removed when a test fails
CLEANFILES = testCompression.hdf5

# Sources for the individual programs
testGreetings_SOURCES = testGreetings.c

testMaths_SOURCES = testMaths.c

testMeshGravityRebuildCheck_SOURCES = testMeshGravityRebuildCheck.c

testRadiationRebuildCheck_SOURCES = testRadiationRebuildCheck.c

testRadiationPairShift_SOURCES = testRadiationPairShift.c

testRadiationHIIConeFrame_SOURCES = testRadiationHIIConeFrame.c

testRadiationHIIConeClaim_SOURCES = testRadiationHIIConeClaim.c

testRadiationPacketSlotGeometry_SOURCES = testRadiationPacketSlotGeometry.c

testGEARMechanicalWeights_SOURCES = testGEARMechanicalWeights.c

testRadiationHIIPassGate_SOURCES = testRadiationHIIPassGate.c

testStarTimestepCaps_SOURCES = testStarTimestepCaps.c

testIOOptionalFieldDefaultWidth_SOURCES = testIOOptionalFieldDefaultWidth.c

testZoomMeshGravity_SOURCES = testZoomMeshGravity.c

testZoomMeshResolutionGuard_SOURCES = testZoomMeshResolutionGuard.c

testAtomic_SOURCES = testAtomic.c

testRandom_SOURCES = testRandom.c

testRandomPoisson_SOURCES = testRandomPoisson.c

testRandomSpacing_SOURCES = testRandomSpacing.c

testRandomCone_SOURCES = testRandomCone.c

testReading_SOURCES = testReading.c

testSelectOutput_SOURCES = testSelectOutput.c

testBoxWrapCellIndex_SOURCES = testBoxWrapCellIndex.c

testCellDxOutsideCheck_SOURCES = testCellDxOutsideCheck.c

testCompression_SOURCES = testCompression.c

testCosmologyAccuracy_SOURCES = testCosmologyAccuracy.c

testOutputList_SOURCES = testOutputList.c

testDistance_SOURCES = testDistance.c

testSymmetry_SOURCES = testSymmetry.c

# Added because of issues using memcmp on clang 4.x
testSymmetry_CFLAGS = $(AM_CFLAGS) -fno-builtin-memcmp

testChemistryFluxAntisymmetry_SOURCES = testChemistryFluxAntisymmetry.c

testChemistryFluxExchangeOnce_SOURCES = testChemistryFluxExchangeOnce.c

testChemistryPositivityLimiter_SOURCES = testChemistryPositivityLimiter.c

testChemistryFluxInterval_SOURCES = testChemistryFluxInterval.c

testChemistryFluxStamp_SOURCES = testChemistryFluxStamp.c

testChemistryInitialMetallicity_SOURCES = testChemistryInitialMetallicity.c

testNeutrinoCosmology_SOURCES = testNeutrinoCosmology.c

testNeutrinoFermiDirac_SOURCES = testNeutrinoFermiDirac.c

testTimeIntegration_SOURCES = testTimeIntegration.c

testActivePair_SOURCES = testActivePair.c

testSortShiftBound_SOURCES = testSortShiftBound.c
testPartitionSpaceToSpace_SOURCES = testPartitionSpaceToSpace.c

test27cells_SOURCES = test27cells.c

test27cells_subset_SOURCES = test27cells.c

test27cells_subset_CFLAGS = $(AM_CFLAGS) -DTEST_DOSELF_SUBSET -DTEST_DOPAIR_SUBSET

test27cellsStars_SOURCES = test27cellsStars.c

test27cellsStars_subset_SOURCES = test27cellsStars.c

test27cellsStars_subset_CFLAGS = $(AM_CFLAGS) -DTEST_DOSELF_SUBSET -DTEST_DOPAIR_SUBSET

test27cellsHydroSinks_SOURCES = test27cellsHydroSinks.c

testSinkApertureRebuild_SOURCES = testSinkApertureRebuild.c

testSinkFormationGasCompleteness_SOURCES = testSinkFormationGasCompleteness.c

testSinkOverlapCriteria_SOURCES = testSinkOverlapCriteria.c

testSinkApertureEdgeRounding_SOURCES = testSinkApertureEdgeRounding.c

testSinkDriftFlags_SOURCES = testSinkDriftFlags.c

testPeriodicBC_SOURCES = testPeriodicBC.c

test125cells_SOURCES = test125cells.c

testParser_SOURCES = testParser.c

testKernel_SOURCES = testKernel.c

testKernelAccuracy_SOURCES = testKernelAccuracy.c

testKernelLongGrav_SOURCES = testKernelLongGrav.c

testFFT_SOURCES = testFFT.c

testInteractions_SOURCES = testInteractions.c

testAdiabaticIndex_SOURCES = testAdiabaticIndex.c

testRiemannExact_SOURCES = testRiemannExact.c

testRiemannTRRS_SOURCES = testRiemannTRRS.c

testRiemannHLLC_SOURCES = testRiemannHLLC.c

testSymmetricMatrix_SOURCES = testSymmetricMatrix.c

testHydroLinearGradients_SOURCES = testHydroLinearGradients.c

testFuseConservation_SOURCES = testFuseConservation.c

testFusePrepareForce_SOURCES = testFusePrepareForce.c

testThreadpool_SOURCES = testThreadpool.c

testSubsetRecursion_SOURCES = testSubsetRecursion.c

testDump_SOURCES = testDump.c

testCSDS_SOURCES = testCSDS.c

testExp_SOURCES = testExp.c

testErfc_SOURCES = testErfc.c

testGravityDerivatives_SOURCES = testGravityDerivatives.c

testGravitySpeed_SOURCES = testGravitySpeed.c

testPotentialSelf_SOURCES = testPotentialSelf.c

testPotentialPair_SOURCES = testPotentialPair.c

testEOS_SOURCES = testEOS.c

testUtilities_SOURCES = testUtilities.c

testCooling_SOURCES = testCooling.c

testCoolingSplit_SOURCES = testCoolingSplit.c

testComovingCooling_SOURCES = testComovingCooling.c

testFeedback_SOURCES = testFeedback.c

# Key arrival test of the geajay cooling module, run by testGeajayKeys.sh. Built
# on request, not by "make check": it needs the option lists of the geajay
# sources and Cloudy tables. Use make testGeajayKeys GEAJAY_SRC=<geajay source>.
EXTRA_PROGRAMS = testGeajayKeys testGeajayCosmicRayRecipe
testGeajayKeys_SOURCES = testGeajayKeys.c
testGeajayKeys_CFLAGS = $(AM_CFLAGS) $(GEAJAY_INCS) -I$(GEAJAY_SRC)/src
testGeajayKeys_LDADD = $(GEAJAY_LIBS)

# Depletion recipe under fast math, run by testGeajayCosmicRayRecipe.sh. The
# program does not compile without -ffast-math.
testGeajayCosmicRayRecipe_SOURCES = testGeajayCosmicRayRecipe.c
testGeajayCosmicRayRecipe_CFLAGS = $(AM_CFLAGS) $(GEAJAY_INCS) -I$(GEAJAY_SRC)/src -ffast-math
testGeajayCosmicRayRecipe_LDADD = $(GEAJAY_LIBS)

testHashmap_SOURCES = testHashmap.c

testLog_SOURCES = testLog.c

testTimeline_SOURCES = testTimeline.c

testForeignPairFlux_SOURCES = testForeignPairFlux.c

testStatisticsKineticEnergy_SOURCES = testStatisticsKineticEnergy.c

testHydroMPIrules_SOURCES = testHydroMPIrules.c

# Tests that need an MPI launcher. Built with the MPI library and run through
# the wrapper script (which skips them when no mpirun is available).
if HAVEMPI
TESTS += testCustomMPI.sh
check_PROGRAMS += testCustomMPI
testCustomMPI_SOURCES = testCustomMPI.c
testCustomMPI_CFLAGS = $(AM_CFLAGS) -DWITH_MPI
# The MPI library pulls in the same extra dependencies as the swift_mpi binary
testCustomMPI_LDFLAGS = ../src/.libs/libswiftsim_mpi.a $(COMMON_LIBS) $(PARMETIS_LIBS) $(METIS_LIBS) $(FFTW_MPI_LIBS) $(VELOCIRAPTOR_MPI_LIBS) $(MPI_THREAD_LIBS)
EXTRA_testCustomMPI_DEPENDENCIES = ../src/.libs/libswiftsim_mpi.a
TESTS += testPartitionWeights
check_PROGRAMS += testPartitionWeights
testPartitionWeights_SOURCES = testPartitionWeights.c
testPartitionWeights_CFLAGS = $(AM_CFLAGS) -DWITH_MPI
testPartitionWeights_LDFLAGS = ../src/.libs/libswiftsim_mpi.a $(COMMON_LIBS) $(PARMETIS_LIBS) $(METIS_LIBS) $(FFTW_MPI_LIBS) $(VELOCIRAPTOR_MPI_LIBS) $(MPI_THREAD_LIBS)
EXTRA_testPartitionWeights_DEPENDENCIES = ../src/.libs/libswiftsim_mpi.a
endif

testSymmetricMatrixDiagonalisation_SOURCES = testSymmetricMatrixDiagonalisation.c

testZoomInit_SOURCES = testZoomInit.c

testGetZoomIJKFunc_SOURCES = testGetZoomIJKFunc.c

testSpaceSplit_SOURCES = testSpaceSplit.c

testZoomRegrid_SOURCES = testZoomRegrid.c

testZoomVoidTree_SOURCES = testZoomVoidTree.c

testZoomRadiationGrid_SOURCES = testZoomRadiationGrid.c

testZoomGravityDown_SOURCES = testZoomGravityDown.c

# Files necessary for distribution
EXTRA_DIST = testReading.sh makeInput.py testActivePair.sh \
             test27cells.sh test27cellsPerturbed.sh testParser.sh testPeriodicBC.sh \
             testPeriodicBCPerturbed.sh test125cells.sh test125cellsPerturbed.sh test125cellsInactive.sh testParserInput.yaml \
             difffloat.py tolerance_125_normal.dat tolerance_125_perturbed.dat \
             tolerance_27_normal.dat tolerance_27_perturbed.dat tolerance_27_perturbed_h.dat tolerance_27_perturbed_h2.dat \
             tolerance_testInteractions.dat tolerance_pair_active.dat tolerance_pair_force_active.dat \
             fft_params.yml tolerance_periodic_BC_normal.dat tolerance_periodic_BC_perturbed.dat \
             testEOS_plot.sh testSelectOutput.sh selectOutput.yml selectOutputParameters.yml testSelectOutput.py \
             output_list_params.yml output_list_time.txt output_list_redshift.txt \
             output_list_scale_factor.txt testEOS_plot.sh \
             test27cellsStars.sh test27cellsStarsPerturbed.sh star_tolerance_27_normal.dat \
             star_tolerance_27_perturbed.dat star_tolerance_27_perturbed_h.dat star_tolerance_27_perturbed_h2.dat \
             test27cellsHydroSinks.sh hydro_sinks_tolerance_27_normal.dat \
             testZoomInit.sh zoom_params_small.yml zoom_params_large.yml zoom_params_cells.yml zoom_params_cells_exact.yml zoom_params_auto.yml testGetZoomIJKFunc.sh \
             testZoomRegrid.sh testZoomVoidTree.sh \
             testNeutrinoCosmology.dat testNeutrinoCosmology.sh testCustomMPI.sh \
             testGeajayPhotoelectricKey.sh testGeajayHeliumStop.sh testGeajayKeys.sh testGeajayInitialSpecies.sh testGeajayCosmicRays.sh testGeajayKeys.cases \
             testGeajayCosmicRaysFire2Cosmology.sh testGeajayDustToGasRatios.sh \
             testGeajayCosmicRayRecipe.c testGeajayCosmicRayRecipe.sh \
             testGeajayRadiativeCoolingKey.sh \
             testGeajayKeys.yml testGeajayStatusFlagsAndRestart.sh \
             testNeighbourRecursion.sh makeNeighbourRecursionIC.py neighbourRecursion.yml
