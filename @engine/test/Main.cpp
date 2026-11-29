#include <iostream>
#include <string_view>

void testTables();
void testMesh();
void testWorld();
void testScenarios();
void testStreamedWorld();
void testSphereEngine();
void testSphereWeatherProjection();
void testVoxelWater();
void testVoxelSolids();
void testDebrisWater();
void testHydraulicScourAndVolumetrics();

int main(int argc, char** argv) {
    std::cout << std::unitbuf;
    if (argc > 1 && std::string_view(argv[1]) == "weather") {
        testSphereWeatherProjection();
        return 0;
    }
    if (argc > 1 && std::string_view(argv[1]) == "water") {
        testVoxelWater();
        return 0;
    }
    if (argc > 1 && std::string_view(argv[1]) == "solids") {
        testVoxelSolids();
        return 0;
    }
    if (argc > 1 && std::string_view(argv[1]) == "debris-water") {
        testDebrisWater();
        return 0;
    }
    if (argc > 1 && std::string_view(argv[1]) == "scour") {
        testHydraulicScourAndVolumetrics();
        return 0;
    }
    testTables();
    testMesh();
    if (argc > 1 && std::string_view(argv[1]) == "mesh") return 0;
    testWorld();
    testScenarios();
    testVoxelWater();
    testVoxelSolids();
    testStreamedWorld();
    testSphereWeatherProjection();
    testSphereEngine();
    testDebrisWater();
    testHydraulicScourAndVolumetrics();
    return 0;
}
