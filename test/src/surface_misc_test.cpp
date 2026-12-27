#include "geometrycentral/surface/exact_geodesics.h"
#include "geometrycentral/surface/simple_polygon_mesh.h"
#include "geometrycentral/surface/surface_mesh_factories.h"
#include "geometrycentral/surface/vertex_position_geometry.h"

#include "load_test_meshes.h"

#include "gtest/gtest.h"

#include <iostream>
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

TEST(ExactGeodesicTest, CollinearGridEdges) {
  // In a flat square every edge midpoint is reachable along a straight line,
  // including those on the continuation of a diagonal through a vertex.
  for (double step : {0.1, 1., 2.5}) {
    std::vector<Vector3> positions;
    std::vector<std::vector<size_t>> faces;
    for (size_t j = 0; j < 4; j++) {
      for (size_t i = 0; i < 4; i++) {
        positions.push_back({i * step, j * step, 0.});
        if (i < 3 && j < 3) {
          size_t a = 4 * j + i;
          faces.push_back({a, a + 1, a + 5});
          faces.push_back({a, a + 5, a + 4});
        }
      }
    }

    auto meshAndGeom = makeManifoldSurfaceMeshAndGeometry(faces, positions);
    auto& mesh = *std::get<0>(meshAndGeom);
    GeodesicAlgorithmExact solver(mesh, *std::get<1>(meshAndGeom));
    solver.propagate(mesh.vertex(0));
    for (Edge e : mesh.edges()) {
      Halfedge he = e.halfedge();
      Vector3 midpoint = 0.5 * (positions[he.tailVertex().getIndex()] + positions[he.tipVertex().getIndex()]);
      EXPECT_NEAR(solver.getDistance(SurfacePoint(e, 0.5)), midpoint.norm(), 1e-10 * step);
    }
  }
}
