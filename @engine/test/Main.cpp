#include <iostream>
#include <string_view>

void testTables();
void testMesh();
void testWorld();
void testScenarios();
void testStreamedWorld();
void testSphereEngine();

int main(int argc, char** argv) {
    std::cout << std::unitbuf;
    testTables();
    testMesh();
    if (argc > 1 && std::string_view(argv[1]) == "mesh") return 0;
    testWorld();
    testScenarios();
    testStreamedWorld();
    testSphereEngine();
    return 0;
}
