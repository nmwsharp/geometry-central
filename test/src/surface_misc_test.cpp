#include "geometrycentral/surface/simple_polygon_mesh.h"

#include "load_test_meshes.h"

#include "gtest/gtest.h"

#include <iostream>
#include <sstream>
#include <string>
#include <unordered_set>


using namespace geometrycentral;
using namespace geometrycentral::surface;
using std::cout;
using std::endl;

class SimplePolygonSuite : public MeshAssetSuite {};

// ============================================================
// =============== SimplePolygonMesh tests
// ============================================================

TEST_F(SimplePolygonSuite, BasicTest) {
  for (MeshAsset& a : allMeshes()) {
    a.printThyName();

    SimplePolygonMesh simpleMesh(a.sourcePath);

    ASSERT_GT(simpleMesh.nFaces(), 0);
    ASSERT_GT(simpleMesh.nVertices(), 0);
  }
}

TEST_F(SimplePolygonSuite, ObjWithoutTexCoordsHasNoParameterization) {
  std::istringstream in("v 0 0 0\nv 1 0 0\nv 0 1 0\nf 1 2 3\n");
  SimplePolygonMesh simpleMesh(in, "obj");

  ASSERT_EQ(simpleMesh.nFaces(), 1);
  EXPECT_FALSE(simpleMesh.hasParameterization());

  // The written file should not refer to texture coordinates which do not exist
  std::ostringstream out;
  simpleMesh.writeMesh(out, "obj");
  EXPECT_NE(out.str().find("f 1 2 3\n"), std::string::npos);
}
