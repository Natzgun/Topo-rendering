cmake_minimum_required(VERSION 3.20)
project(TopologyLab VERSION 0.1.0 LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Debug CACHE STRING "Build type" FORCE)
endif()

option(TOPOLOGY_BUILD_VIEWER "Build the interactive OpenGL viewer" ON)
find_path(GLM_INCLUDE_DIR glm/glm.hpp REQUIRED)
find_path(BOOST_MULTIPRECISION_INCLUDE_DIR boost/multiprecision/cpp_int.hpp REQUIRED)
find_package(ZLIB REQUIRED)
find_package(Threads REQUIRED)
find_package(OpenSSL REQUIRED COMPONENTS Crypto)
find_package(TTKVTK CONFIG REQUIRED)

# The mathematical code has no windowing or OpenGL dependency.
add_library(topology_core src/geometry/Surface.cpp src/topology/Graph.cpp
    src/topology/Mapper.cpp src/topology/LevelSet.cpp src/topology/GraphLayout.cpp
    src/medical/Volume.cpp src/medical/VolumeRoi.cpp src/medical/VolumeTopology.cpp
    src/medical/ResearchSeries.cpp src/medical/BasinNavigation.cpp
    src/medical/TtkVolumeTopology.cpp
    src/medical/IntensityExample.cpp src/medical/ContourBranches.cpp src/medical/MedicalTopologyCache.cpp
    src/medical/MedicalStudy.cpp src/medical/MedicalModes.cpp src/medical/ReferenceCase.cpp src/medical/TopologyEvaluation.cpp src/medical/BranchNavigation.cpp src/medical/BranchMetrics.cpp src/medical/ViewerTrees.cpp
    src/medical/TrilinearField.cpp
    src/medical/TrilinearFaces.cpp
    src/medical/TrilinearBody.cpp
    src/medical/TrilinearCellGraph.cpp
    src/medical/TrilinearConnectivity.cpp
    src/medical/TrilinearLevelSet.cpp
    src/medical/TrilinearLevelComponents.cpp
    src/medical/TrilinearStationaryValues.cpp
    src/medical/TrilinearEventSchedule.cpp
    src/medical/TrilinearBand.cpp
    src/medical/TrilinearContourTree.cpp
    src/medical/TrilinearTreeReduction.cpp
    src/medical/TrilinearTreeSample.cpp
    src/medical/TrilinearExploration.cpp
    src/medical/TrilinearContinuousMeasures.cpp
    src/medical/TrilinearCellKernel.cpp
    src/medical/TrilinearImplicitGraph.cpp
    src/medical/TrilinearGraphOrder.cpp
    src/medical/TrilinearProductionTree.cpp src/medical/TrilinearCache.cpp
    src/medical/TrilinearProductionSample.cpp
    src/medical/TrilinearNativeMeasures.cpp
    src/medical/TrilinearRay.cpp
    src/medical/TrilinearCancellation.cpp
    src/medical/TrilinearNodeLocation.cpp
    src/medical/TrilinearCancellationPaths.cpp
    src/medical/TrilinearTubeRadius.cpp
    src/medical/TrilinearCancellationConstruction.cpp
    src/graphics/VolumeLighting.cpp src/medical/LabelSurface.cpp)
target_link_libraries(topology_core PUBLIC ZLIB::ZLIB Threads::Threads OpenSSL::Crypto)
target_link_libraries(topology_core PRIVATE ttk::vtk::ttkMergeTree ttk::vtk::ttkReebGraph)
if(TARGET ttk::vtk::ttkMorseSmaleComplex AND TARGET ttk::vtk::ttkTopologicalSimplificationByPersistence)
    target_link_libraries(topology_core PRIVATE
        ttk::vtk::ttkMorseSmaleComplex ttk::vtk::ttkTopologicalSimplificationByPersistence)
    target_compile_definitions(topology_core PRIVATE TOPOLOGY_HAVE_TTK_BASINS)
else()
    message(STATUS "TTK basin research backend disabled (required TTK modules missing)")
endif()
target_compile_definitions(topology_core PRIVATE TOPOLOGY_VTK_VERSION="${VTK_VERSION}")
target_include_directories(topology_core PUBLIC include ${GLM_INCLUDE_DIR})
target_include_directories(topology_core PUBLIC ${BOOST_MULTIPRECISION_INCLUDE_DIR})
target_compile_options(topology_core PRIVATE -Wall -Wextra -Wpedantic)
add_executable(trilinear_reference tools/TrilinearReference.cpp)
target_link_libraries(trilinear_reference PRIVATE topology_core)
target_compile_options(trilinear_reference PRIVATE -Wall -Wextra -Wpedantic)
add_executable(trilinear_cell_audit tools/TrilinearCellAudit.cpp)
target_link_libraries(trilinear_cell_audit PRIVATE topology_core)
add_executable(trilinear_production tools/TrilinearProduction.cpp)
target_link_libraries(trilinear_production PRIVATE topology_core)
add_executable(topology_audit tools/TopologyAudit.cpp)
target_link_libraries(topology_audit PRIVATE topology_core)
add_executable(topology_eval tools/TopologyEval.cpp)
target_link_libraries(topology_eval PRIVATE topology_core Threads::Threads)
target_compile_options(topology_eval PRIVATE -Wall -Wextra -Wpedantic)
add_executable(viewer_eval tools/ViewerEval.cpp)
target_link_libraries(viewer_eval PRIVATE topology_core Threads::Threads)
target_compile_options(viewer_eval PRIVATE -Wall -Wextra -Wpedantic)
add_executable(research_ingest tools/ResearchIngest.cpp)
target_link_libraries(research_ingest PRIVATE topology_core)
target_compile_options(research_ingest PRIVATE -Wall -Wextra -Wpedantic)
set(TOPOLOGY_TTK_BUILD_ID "unrecorded" CACHE STRING "TTK version/build identifier for offline basin manifests")
set_source_files_properties(src/medical/MedicalTopologyCache.cpp PROPERTIES COMPILE_DEFINITIONS
    "TOPOLOGY_BASIN_BUILD=\"TTK:${TOPOLOGY_TTK_BUILD_ID}/VTK:${VTK_VERSION}\"")
target_compile_definitions(research_ingest PRIVATE
    TOPOLOGY_BASIN_BUILD="TTK:${TOPOLOGY_TTK_BUILD_ID}/VTK:${VTK_VERSION}")

if(TOPOLOGY_BUILD_VIEWER)
    find_package(OpenGL REQUIRED)
    find_package(PkgConfig REQUIRED)
    pkg_check_modules(GLFW REQUIRED IMPORTED_TARGET glfw3)
    add_library(imgui STATIC vendor/imgui/imgui.cpp vendor/imgui/imgui_draw.cpp
        vendor/imgui/imgui_tables.cpp vendor/imgui/imgui_widgets.cpp
        vendor/imgui/backends/imgui_impl_glfw.cpp
        vendor/imgui/backends/imgui_impl_opengl3.cpp)
    target_include_directories(imgui PUBLIC vendor/imgui vendor/imgui/backends)
    target_link_libraries(imgui PUBLIC PkgConfig::GLFW OpenGL::GL ${CMAKE_DL_LIBS})

    add_executable(topology_lab src/main.cpp src/app/Application.cpp src/app/Gui.cpp
        src/graphics/Window.cpp src/graphics/Shader.cpp src/graphics/Buffer.cpp
        src/graphics/Renderer.cpp src/graphics/VolumeRenderer.cpp src/app/MedicalView.cpp
        src/app/IntensityView.cpp src/app/BasinView.cpp src/app/BasinPresentation.cpp src/app/MedicalBranches.cpp
        src/app/MedicalAnalysis.cpp src/app/MedicalDisplay.cpp src/app/MedicalTrilinear.cpp
        src/app/MedicalHybrid.cpp src/app/MedicalRegions.cpp src/app/MedicalStudy.cpp
        src/graphics/VolumeTrilinear.cpp src/graphics/HybridSurfaceRenderer.cpp)
    set_source_files_properties(src/app/BasinPresentation.cpp PROPERTIES COMPILE_DEFINITIONS
        "TOPOLOGY_BASIN_BUILD=\"TTK:${TOPOLOGY_TTK_BUILD_ID}/VTK:${VTK_VERSION}\"")
    target_link_libraries(topology_lab PRIVATE topology_core imgui Threads::Threads)
    target_compile_definitions(topology_lab PRIVATE
        TOPOLOGY_SHADER_DIR="${CMAKE_CURRENT_SOURCE_DIR}/shaders"
        TOPOLOGY_CT_DIR="${CMAKE_CURRENT_SOURCE_DIR}/ct-org")
    target_compile_options(topology_lab PRIVATE -Wall -Wextra -Wpedantic)
endif()

include(CTest)
if(BUILD_TESTING)
    add_executable(trilinear_cancellation_path_tests tests/TrilinearCancellationPathTests.cpp)
    target_link_libraries(trilinear_cancellation_path_tests PRIVATE topology_core)
    add_test(NAME trilinear_cancellation_paths COMMAND trilinear_cancellation_path_tests)
    add_executable(trilinear_node_location_tests tests/TrilinearNodeLocationTests.cpp)
    target_link_libraries(trilinear_node_location_tests PRIVATE topology_core)
    add_test(NAME trilinear_node_locations COMMAND trilinear_node_location_tests)
    add_executable(trilinear_cancellation_tests tests/TrilinearCancellationTests.cpp)
    target_link_libraries(trilinear_cancellation_tests PRIVATE topology_core)
    add_test(NAME trilinear_cancellation_reference COMMAND trilinear_cancellation_tests)
    if(TOPOLOGY_BUILD_VIEWER)
        add_executable(shader_tests tests/ShaderTests.cpp src/graphics/Shader.cpp)
        target_include_directories(shader_tests PRIVATE include ${GLM_INCLUDE_DIR} ${OPENGL_INCLUDE_DIR})
        target_compile_definitions(shader_tests PRIVATE
            TOPOLOGY_SHADER_DIR="${CMAKE_CURRENT_SOURCE_DIR}/shaders")
        add_test(NAME shader_uniform_cache COMMAND shader_tests)
    endif()
    add_executable(medical_mode_tests tests/MedicalModeTests.cpp)
    target_link_libraries(medical_mode_tests PRIVATE topology_core)
    add_test(NAME medical_mode_invariants COMMAND medical_mode_tests)
    add_executable(reference_case_tests tests/ReferenceCaseTests.cpp)
    target_link_libraries(reference_case_tests PRIVATE topology_core)
    add_test(NAME reference_case_invariants COMMAND reference_case_tests)
    add_executable(topology_evaluation_tests tests/TopologyEvaluationTests.cpp)
    target_link_libraries(topology_evaluation_tests PRIVATE topology_core)
    add_test(NAME topology_evaluation_invariants COMMAND topology_evaluation_tests)
    add_executable(topology_evaluation_trilinear_tests tests/TopologyEvaluationTrilinearTests.cpp)
    target_link_libraries(topology_evaluation_trilinear_tests PRIVATE topology_core)
    add_test(NAME topology_evaluation_trilinear_agreement COMMAND topology_evaluation_trilinear_tests)
    add_executable(branch_navigation_tests tests/BranchNavigationTests.cpp)
    target_link_libraries(branch_navigation_tests PRIVATE topology_core)
    add_test(NAME branch_navigation_invariants COMMAND branch_navigation_tests)
    add_executable(branch_metrics_tests tests/BranchMetricsTests.cpp)
    target_link_libraries(branch_metrics_tests PRIVATE topology_core)
    add_test(NAME branch_metrics_invariants COMMAND branch_metrics_tests)
    add_executable(viewer_trees_tests tests/ViewerTreesTests.cpp)
    target_link_libraries(viewer_trees_tests PRIVATE topology_core)
    add_test(NAME viewer_trees_invariants COMMAND viewer_trees_tests)
    add_executable(medical_study_tests tests/MedicalStudyTests.cpp)
    target_link_libraries(medical_study_tests PRIVATE topology_core)
    add_test(NAME medical_study_invariants COMMAND medical_study_tests)
    find_package(Python3 COMPONENTS Interpreter QUIET)
    if(Python3_Interpreter_FOUND)
        add_test(NAME weber_probe_diagnostics COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/WeberProbeTests.py $<TARGET_FILE:trilinear_production>)
        add_test(NAME medical_study_export COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/MedicalStudyExport.py $<TARGET_FILE:medical_study_tests>)
        # Research pipeline (tools/research): needs the topology-research micromamba env.
        find_program(TOPOLOGY_RESEARCH_PYTHON python
            PATHS $ENV{HOME}/micromamba/envs/topology-research/bin NO_DEFAULT_PATH)
        if(TOPOLOGY_RESEARCH_PYTHON)
            add_test(NAME research_pipeline_python COMMAND ${TOPOLOGY_RESEARCH_PYTHON} -m pytest -q
                ${CMAKE_CURRENT_SOURCE_DIR}/tools/research/tests)
        endif()
        add_test(NAME viewer_eval_cli COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/ViewerEvalCli.py $<TARGET_FILE:viewer_eval>)
        add_test(NAME topology_eval_cli COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/TopologyEvalCli.py $<TARGET_FILE:topology_eval>)
        if(TOPOLOGY_BUILD_VIEWER)
            add_test(NAME medical_cli COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/MedicalCliTests.py $<TARGET_FILE:topology_lab>)
        endif()
    endif()
    add_executable(region_selection_tests tests/RegionSelectionTests.cpp)
    target_link_libraries(region_selection_tests PRIVATE topology_core)
    add_test(NAME region_selection_invariants COMMAND region_selection_tests)
    add_executable(medical_cache_tests tests/MedicalTopologyCacheTests.cpp)
    target_link_libraries(medical_cache_tests PRIVATE topology_core)
    add_test(NAME medical_cache_invariants COMMAND medical_cache_tests)
    add_executable(slice_region_tests tests/SliceRegionTests.cpp)
    target_link_libraries(slice_region_tests PRIVATE topology_core)
    add_test(NAME guided_slice_region_invariants COMMAND slice_region_tests)
    add_executable(label_surface_tests tests/LabelSurfaceTests.cpp)
    target_link_libraries(label_surface_tests PRIVATE topology_core)
    add_test(NAME label_surface_invariants COMMAND label_surface_tests)
    add_executable(topology_tests tests/TopologyTests.cpp)
    target_link_libraries(topology_tests PRIVATE topology_core)
    add_test(NAME topology_invariants COMMAND topology_tests)
    add_executable(medical_tests tests/MedicalTests.cpp)
    target_link_libraries(medical_tests PRIVATE topology_core)
    add_test(NAME medical_invariants COMMAND medical_tests)
    add_executable(volume_roi_tests tests/VolumeRoiTests.cpp)
    target_link_libraries(volume_roi_tests PRIVATE topology_core)
    add_test(NAME volume_roi_invariants COMMAND volume_roi_tests)
    add_executable(basin_partition_tests tests/BasinPartitionTests.cpp)
    target_link_libraries(basin_partition_tests PRIVATE topology_core)
    add_test(NAME basin_partition_invariants COMMAND basin_partition_tests)
    set_tests_properties(basin_partition_invariants PROPERTIES SKIP_RETURN_CODE 77)
    add_test(NAME topology_audit_example COMMAND topology_audit)
    add_executable(trilinear_field_tests tests/TrilinearFieldTests.cpp)
    target_link_libraries(trilinear_field_tests PRIVATE topology_core)
    add_test(NAME trilinear_field_invariants COMMAND trilinear_field_tests)
    add_executable(trilinear_critical_tests tests/TrilinearCriticalTests.cpp)
    target_link_libraries(trilinear_critical_tests PRIVATE topology_core)
    add_test(NAME trilinear_critical_invariants COMMAND trilinear_critical_tests)
    add_executable(trilinear_cell_tests tests/TrilinearCellTests.cpp)
    target_link_libraries(trilinear_cell_tests PRIVATE topology_core)
    add_test(NAME trilinear_cell_connectivity COMMAND trilinear_cell_tests)
    add_executable(trilinear_exact_tests tests/TrilinearExactTests.cpp)
    target_include_directories(trilinear_exact_tests PRIVATE include ${GLM_INCLUDE_DIR}
        ${BOOST_MULTIPRECISION_INCLUDE_DIR})
    add_test(NAME trilinear_exact_predicates COMMAND trilinear_exact_tests)
    add_executable(trilinear_connectivity_tests tests/TrilinearConnectivityTests.cpp
        tests/TrilinearConnectivityCorpus.cpp)
    target_link_libraries(trilinear_connectivity_tests PRIVATE topology_core)
    add_test(NAME trilinear_exact_connectivity COMMAND trilinear_connectivity_tests)
    add_executable(trilinear_level_tests tests/TrilinearLevelSetTests.cpp)
    target_link_libraries(trilinear_level_tests PRIVATE topology_core)
    add_test(NAME trilinear_level_connectivity COMMAND trilinear_level_tests)
    add_executable(trilinear_level_components_tests tests/TrilinearLevelComponentsTests.cpp)
    target_link_libraries(trilinear_level_components_tests PRIVATE topology_core)
    add_test(NAME trilinear_global_level_components COMMAND trilinear_level_components_tests)
    add_executable(trilinear_stationary_value_tests tests/TrilinearStationaryValueTests.cpp)
    target_link_libraries(trilinear_stationary_value_tests PRIVATE topology_core)
    add_test(NAME trilinear_stationary_values COMMAND trilinear_stationary_value_tests)
    add_executable(trilinear_event_schedule_tests tests/TrilinearEventScheduleTests.cpp)
    target_link_libraries(trilinear_event_schedule_tests PRIVATE topology_core)
    add_test(NAME trilinear_event_schedule COMMAND trilinear_event_schedule_tests)
    add_executable(trilinear_band_tests tests/TrilinearBandTests.cpp)
    target_link_libraries(trilinear_band_tests PRIVATE topology_core)
    add_test(NAME trilinear_band_connectivity COMMAND trilinear_band_tests)
    add_executable(trilinear_band_filter_tests tests/TrilinearBandFilterTests.cpp)
    target_include_directories(trilinear_band_filter_tests PRIVATE src)
    target_link_libraries(trilinear_band_filter_tests PRIVATE topology_core)
    add_test(NAME trilinear_band_filter COMMAND trilinear_band_filter_tests)
    add_executable(trilinear_tree_tests tests/TrilinearContourTreeTests.cpp)
    target_link_libraries(trilinear_tree_tests PRIVATE topology_core)
    add_test(NAME trilinear_contour_tree COMMAND trilinear_tree_tests)
    add_executable(trilinear_exploration_tests tests/TrilinearExplorationTests.cpp)
    target_link_libraries(trilinear_exploration_tests PRIVATE topology_core)
    add_test(NAME trilinear_branch_exploration COMMAND trilinear_exploration_tests)
    add_executable(trilinear_exploration_identity_tests tests/TrilinearExplorationIdentityTests.cpp)
    target_link_libraries(trilinear_exploration_identity_tests PRIVATE topology_core)
    add_test(NAME trilinear_exploration_identity COMMAND trilinear_exploration_identity_tests)
    add_executable(trilinear_continuous_measure_tests tests/TrilinearContinuousMeasureTests.cpp)
    target_link_libraries(trilinear_continuous_measure_tests PRIVATE topology_core)
    add_test(NAME trilinear_continuous_measures COMMAND trilinear_continuous_measure_tests)
    add_test(NAME trilinear_reference_smoke COMMAND trilinear_reference --criterion volume --threshold 9 --select 0)
    add_test(NAME trilinear_reference_uncertainty COMMAND trilinear_reference --criterion volume --threshold 9 --max-boxes 0)
    add_executable(trilinear_kernel_tests tests/TrilinearCellKernelTests.cpp)
    target_link_libraries(trilinear_kernel_tests PRIVATE topology_core)
    add_test(NAME trilinear_production_cell_kernel COMMAND trilinear_kernel_tests)
    add_executable(trilinear_kernel_gluing_tests tests/TrilinearKernelGluingTests.cpp)
    target_link_libraries(trilinear_kernel_gluing_tests PRIVATE topology_core)
    add_test(NAME trilinear_kernel_gluing COMMAND trilinear_kernel_gluing_tests)
    add_executable(trilinear_production_tree_tests tests/TrilinearProductionTreeTests.cpp)
    target_link_libraries(trilinear_production_tree_tests PRIVATE topology_core)
    add_test(NAME trilinear_production_tree COMMAND trilinear_production_tree_tests)
    add_executable(trilinear_graph_order_tests tests/TrilinearGraphOrderTests.cpp)
    target_link_libraries(trilinear_graph_order_tests PRIVATE topology_core)
    add_test(NAME trilinear_graph_order COMMAND trilinear_graph_order_tests)
    add_executable(trilinear_lookup_tests tests/TrilinearLookupTests.cpp)
    target_link_libraries(trilinear_lookup_tests PRIVATE topology_core)
    add_test(NAME trilinear_production_lookup COMMAND trilinear_lookup_tests)
    add_executable(trilinear_cache_tests tests/TrilinearCacheTests.cpp)
    target_link_libraries(trilinear_cache_tests PRIVATE topology_core)
    add_test(NAME trilinear_cache_invariants COMMAND trilinear_cache_tests)
    add_executable(trilinear_production_measure_tests tests/TrilinearProductionMeasureTests.cpp)
    target_link_libraries(trilinear_production_measure_tests PRIVATE topology_core)
    add_test(NAME trilinear_production_measures COMMAND trilinear_production_measure_tests)
    add_executable(trilinear_ray_tests tests/TrilinearRayTests.cpp)
    target_link_libraries(trilinear_ray_tests PRIVATE topology_core)
    add_test(NAME trilinear_ray_reference COMMAND trilinear_ray_tests)
    add_test(NAME trilinear_production_smoke COMMAND trilinear_production)
    add_test(NAME trilinear_production_exploration_smoke COMMAND trilinear_production --explore)
    add_test(NAME trilinear_production_ray_smoke COMMAND trilinear_production --ray-reference)
    add_executable(branch_tests tests/BranchTests.cpp)
    target_link_libraries(branch_tests PRIVATE topology_core)
    add_test(NAME branch_invariants COMMAND branch_tests)
    add_executable(intensity_tests tests/IntensityTests.cpp)
    target_link_libraries(intensity_tests PRIVATE topology_core)
    add_test(NAME intensity_example COMMAND intensity_tests)
    add_executable(transfer_function_tests tests/TransferFunctionTests.cpp)
    target_link_libraries(transfer_function_tests PRIVATE topology_core)
    add_test(NAME transfer_function_invariants COMMAND transfer_function_tests)
    add_executable(volume_lighting_tests tests/VolumeLightingTests.cpp)
    target_link_libraries(volume_lighting_tests PRIVATE topology_core)
    add_test(NAME volume_lighting_invariants COMMAND volume_lighting_tests)
    add_executable(volume_render_settings_tests tests/VolumeRenderSettingsTests.cpp)
    target_link_libraries(volume_render_settings_tests PRIVATE topology_core)
    add_test(NAME volume_render_settings_invariants COMMAND volume_render_settings_tests)
    option(TOPOLOGY_TEST_GPU "Run rendering tests (requires a display)" OFF)
    if(TOPOLOGY_BUILD_VIEWER AND TOPOLOGY_TEST_GPU)
        add_executable(region_rendering_tests tests/RegionRenderingTests.cpp
            src/graphics/Window.cpp src/graphics/Shader.cpp src/graphics/VolumeRenderer.cpp
            src/graphics/Renderer.cpp src/graphics/Buffer.cpp src/graphics/VolumeTrilinear.cpp
            src/graphics/HybridSurfaceRenderer.cpp)
        target_link_libraries(region_rendering_tests PRIVATE topology_core PkgConfig::GLFW OpenGL::GL)
        target_compile_definitions(region_rendering_tests PRIVATE
            TOPOLOGY_SHADER_DIR="${CMAKE_CURRENT_SOURCE_DIR}/shaders")
        add_test(NAME region_rendering COMMAND region_rendering_tests)
        add_executable(hybrid_rendering_tests tests/HybridRenderingTests.cpp
            src/graphics/Window.cpp src/graphics/Shader.cpp src/graphics/VolumeRenderer.cpp
            src/graphics/Renderer.cpp src/graphics/Buffer.cpp src/graphics/VolumeTrilinear.cpp
            src/graphics/HybridSurfaceRenderer.cpp)
        target_link_libraries(hybrid_rendering_tests PRIVATE topology_core PkgConfig::GLFW OpenGL::GL)
        target_compile_definitions(hybrid_rendering_tests PRIVATE
            TOPOLOGY_SHADER_DIR="${CMAKE_CURRENT_SOURCE_DIR}/shaders")
        add_test(NAME hybrid_rendering COMMAND hybrid_rendering_tests)
        set_tests_properties(hybrid_rendering PROPERTIES SKIP_RETURN_CODE 77)
        add_executable(transfer_rendering_tests tests/TransferRenderingTests.cpp
            tests/VolumePerformance.cpp
            src/graphics/Window.cpp src/graphics/Shader.cpp src/graphics/Buffer.cpp
            src/graphics/Renderer.cpp src/graphics/VolumeRenderer.cpp src/graphics/VolumeTrilinear.cpp
            src/graphics/HybridSurfaceRenderer.cpp)
        target_link_libraries(transfer_rendering_tests PRIVATE topology_core
            PkgConfig::GLFW OpenGL::GL)
        target_compile_definitions(transfer_rendering_tests PRIVATE
            TOPOLOGY_SHADER_DIR="${CMAKE_CURRENT_SOURCE_DIR}/shaders")
        add_test(NAME transfer_rendering COMMAND transfer_rendering_tests)
        add_test(NAME discrete_material_rendering COMMAND transfer_rendering_tests --discrete-materials)
        # Exercise the real medical UI and ImGui draw ordering, not a mock layout.
        get_target_property(VIEWER_TEST_SOURCES topology_lab SOURCES)
        list(REMOVE_ITEM VIEWER_TEST_SOURCES src/main.cpp)
        add_executable(medical_ui_tests tests/MedicalUiTests.cpp ${VIEWER_TEST_SOURCES})
        target_link_libraries(medical_ui_tests PRIVATE topology_core imgui Threads::Threads)
        target_compile_definitions(medical_ui_tests PRIVATE
            TOPOLOGY_SHADER_DIR="${CMAKE_CURRENT_SOURCE_DIR}/shaders"
            TOPOLOGY_CT_DIR="${CMAKE_CURRENT_SOURCE_DIR}/ct-org")
        find_package(Python3 COMPONENTS Interpreter QUIET)
        # On hybrid-graphics laptops the viewer must run on the dedicated GPU (prime-run); on the
        # integrated one it falls back to slow software rendering and the tests time out.
        find_program(PRIME_RUN prime-run)
        if(Python3_Interpreter_FOUND)
            add_test(NAME trilinear_viewer_smoke COMMAND ${PRIME_RUN} ${Python3_EXECUTABLE}
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/TrilinearViewerSmoke.py $<TARGET_FILE:topology_lab>
                $<TARGET_FILE:medical_ui_tests>)
        endif()
    endif()
endif()
