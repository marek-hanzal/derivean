#include <iostream>
#include <string_view>

void testTables();
void testMesh();
void testWorld();
void testScenarios();
void testStreamedWorld();
void testL5CheckpointReuse();
void testDayTimeRealTimeAccounting();
void testSphereEngine();
void testTsunamiCoast();
void testSphereWeatherProjection();
void testVoxelWater();
void testVoxelSolids();
void testDebrisWater();
void testCover();
void testVolcanicAsh();
void testVolcanicGround();

int main(int argc, char** argv) {
    std::cout << std::unitbuf;
    if (argc > 1 && std::string_view(argv[1]) == "weather") {
        testSphereWeatherProjection();
        return 0;
    }
    if (argc > 1 && std::string_view(argv[1]) == "tsunami") {
        testTsunamiCoast();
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
    if (argc > 1 && std::string_view(argv[1]) == "cover") {
        testCover();
        return 0;
    }
    if (argc > 1 && std::string_view(argv[1]) == "ash-fall") {
        testVolcanicAsh();
        return 0;
    }
    if (argc > 1 && std::string_view(argv[1]) == "volcanic-ground") {
        testVolcanicGround();
        return 0;
    }
    if (argc > 1 && std::string_view(argv[1]) == "checkpoint") {
        testL5CheckpointReuse();
        return 0;
    }
    if (argc > 1 && std::string_view(argv[1]) == "daytime") {
        testDayTimeRealTimeAccounting();
        return 0;
    }
    testTables();
    testMesh();
    if (argc > 1 && std::string_view(argv[1]) == "mesh") return 0;
    testWorld();
    testCover();
    testVolcanicAsh();
    testVolcanicGround();
    testScenarios();
    testVoxelWater();
    testVoxelSolids();
    testStreamedWorld();
    testSphereWeatherProjection();
    testSphereEngine();
    testTsunamiCoast();
    testDebrisWater();
    return 0;
}
