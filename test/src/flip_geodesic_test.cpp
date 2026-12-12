#include "geometrycentral/surface/flip_geodesics.h"
#include "geometrycentral/surface/manifold_surface_mesh.h"
#include "geometrycentral/surface/surface_mesh_factories.h"
#include "geometrycentral/surface/vertex_position_geometry.h"
#include "geometrycentral/surface/mesh_graph_algorithms.h"

#include "geometrycentral/utilities/utilities.h"
#include "load_test_meshes.h"

#include "gtest/gtest.h"

#include <string>

using namespace geometrycentral;
using namespace geometrycentral::surface;

class FlipGeodesicSuite : public MeshAssetSuite {};


// ============================================================
// =============== Construction
// ============================================================

TEST_F(FlipGeodesicSuite, ConstructFromDijkstra) {
  for (const MeshAsset& a : {getAsset("fox.ply", true), getAsset("cat_head.obj", true)}) {
    a.printThyName();
    ManifoldSurfaceMesh& mesh = *a.manifoldMesh;
    VertexPositionGeometry& geom = *a.geometry;

    std::unique_ptr<FlipEdgeNetwork> network =
        FlipEdgeNetwork::constructFromDijkstraPath(mesh, geom, mesh.vertex(0), mesh.vertex(mesh.nVertices() / 2));

    ASSERT_NE(network, nullptr);
    ASSERT_EQ(network->paths.size(), 1);
    EXPECT_GT(network->paths[0]->size(), 0);
  }
}

TEST_F(FlipGeodesicSuite, ConstructFromPiecewiseDijkstra) {
  for (const MeshAsset& a : {getAsset("fox.ply", true), getAsset("cat_head.obj", true)}) {
    a.printThyName();
    ManifoldSurfaceMesh& mesh = *a.manifoldMesh;
    VertexPositionGeometry& geom = *a.geometry;

    size_t nV = mesh.nVertices();
    std::vector<Vertex> waypoints = {mesh.vertex(0), mesh.vertex(nV / 3), mesh.vertex(2 * nV / 3)};

    std::unique_ptr<FlipEdgeNetwork> network =
        FlipEdgeNetwork::constructFromPiecewiseDijkstraPath(mesh, geom, waypoints, false);

    ASSERT_NE(network, nullptr);
    ASSERT_EQ(network->paths.size(), 1);
    EXPECT_GT(network->paths[0]->size(), 0);
  }
}

TEST_F(FlipGeodesicSuite, ConstructClosedLoop) {
  for (const MeshAsset& a : {getAsset("fox.ply", true), getAsset("cat_head.obj", true)}) {
    a.printThyName();
    ManifoldSurfaceMesh& mesh = *a.manifoldMesh;
    VertexPositionGeometry& geom = *a.geometry;

    size_t nV = mesh.nVertices();
    std::vector<Vertex> waypoints = {mesh.vertex(0), mesh.vertex(nV / 3), mesh.vertex(2 * nV / 3)};

    std::unique_ptr<FlipEdgeNetwork> network =
        FlipEdgeNetwork::constructFromPiecewiseDijkstraPath(mesh, geom, waypoints, /*closed=*/true);

    ASSERT_NE(network, nullptr);
    ASSERT_EQ(network->paths.size(), 1);
    EXPECT_TRUE(network->paths[0]->isClosed);
  }
}


// ============================================================
// =============== Shortening
// ============================================================

TEST_F(FlipGeodesicSuite, ShortenedPathIsStraight) {
  for (const MeshAsset& a : {getAsset("fox.ply", true), getAsset("cat_head.obj", true)}) {
    a.printThyName();
    ManifoldSurfaceMesh& mesh = *a.manifoldMesh;
    VertexPositionGeometry& geom = *a.geometry;

    std::unique_ptr<FlipEdgeNetwork> network =
        FlipEdgeNetwork::constructFromDijkstraPath(mesh, geom, mesh.vertex(0), mesh.vertex(mesh.nVertices() / 2));
    ASSERT_NE(network, nullptr);

    network->iterativeShorten();

    EXPECT_GE(network->minAngle(), M_PI - network->EPS_ANGLE);
  }
}

TEST_F(FlipGeodesicSuite, ShorteningDoesNotIncreaseLength) {
  for (const MeshAsset& a : {getAsset("fox.ply", true), getAsset("cat_head.obj", true)}) {
    a.printThyName();
    ManifoldSurfaceMesh& mesh = *a.manifoldMesh;
    VertexPositionGeometry& geom = *a.geometry;

    std::unique_ptr<FlipEdgeNetwork> network =
        FlipEdgeNetwork::constructFromDijkstraPath(mesh, geom, mesh.vertex(0), mesh.vertex(mesh.nVertices() / 2));
    ASSERT_NE(network, nullptr);

    double lengthBefore = network->length();
    network->iterativeShorten();
    double lengthAfter = network->length();

    EXPECT_LE(lengthAfter, lengthBefore + 1e-6);
  }
}

// ============================================================
// =============== Piecewise Dijkstra overlap removal
// ============================================================

// See: https://github.com/nmwsharp/geometry-central/pull/237

// Small 5-triangle mesh for overlap-removal tests
namespace {
std::tuple<std::unique_ptr<ManifoldSurfaceMesh>, std::unique_ptr<VertexPositionGeometry>> buildOverlapTestMesh() {
  std::vector<Vector3> verts = {{0, 0, 0}, {0, 3, 0}, {0, 3, 1}, {0, 5, 0}, {0, 5, 5}, {0, 3, 2}, {0, 5, 0}};
  std::vector<std::vector<size_t>> faces = {{0, 1, 6}, {1, 3, 4}, {2, 1, 4}, {2, 4, 5}, {1, 2, 6}};
  return makeManifoldSurfaceMeshAndGeometry(faces, verts);
}
} // namespace

TEST_F(FlipGeodesicSuite, PiecewiseDijkstraSingleDetour) {
  std::unique_ptr<ManifoldSurfaceMesh> meshPtr;
  std::unique_ptr<VertexPositionGeometry> geomPtr;
  std::tie(meshPtr, geomPtr) = buildOverlapTestMesh();
  ManifoldSurfaceMesh& mesh = *meshPtr;
  VertexPositionGeometry& geom = *geomPtr;

  std::vector<Vertex> path = {mesh.vertex(0), mesh.vertex(2), mesh.vertex(3)};
  std::unique_ptr<FlipEdgeNetwork> network =
      FlipEdgeNetwork::constructFromPiecewiseDijkstraPath(mesh, geom, path, false);

  ASSERT_EQ(network->paths.size(), 1);
  EXPECT_EQ(network->paths[0]->getHalfedgeList().size(), 2);
}

TEST_F(FlipGeodesicSuite, PiecewiseDijkstraMultipleOverlapAtStart) {
  std::unique_ptr<ManifoldSurfaceMesh> meshPtr;
  std::unique_ptr<VertexPositionGeometry> geomPtr;
  std::tie(meshPtr, geomPtr) = buildOverlapTestMesh();
  ManifoldSurfaceMesh& mesh = *meshPtr;
  VertexPositionGeometry& geom = *geomPtr;

  std::vector<Vertex> path = {mesh.vertex(1), mesh.vertex(5), mesh.vertex(3)};
  std::unique_ptr<FlipEdgeNetwork> network =
      FlipEdgeNetwork::constructFromPiecewiseDijkstraPath(mesh, geom, path, false);

  ASSERT_EQ(network->paths.size(), 1);
  EXPECT_EQ(network->paths[0]->getHalfedgeList().size(), 1);
}

TEST_F(FlipGeodesicSuite, PiecewiseDijkstraMultipleOverlapAtEnd) {
  std::unique_ptr<ManifoldSurfaceMesh> meshPtr;
  std::unique_ptr<VertexPositionGeometry> geomPtr;
  std::tie(meshPtr, geomPtr) = buildOverlapTestMesh();
  ManifoldSurfaceMesh& mesh = *meshPtr;
  VertexPositionGeometry& geom = *geomPtr;

  std::vector<Vertex> path = {mesh.vertex(0), mesh.vertex(2), mesh.vertex(5), mesh.vertex(1)};
  std::unique_ptr<FlipEdgeNetwork> network =
      FlipEdgeNetwork::constructFromPiecewiseDijkstraPath(mesh, geom, path, false);

  ASSERT_EQ(network->paths.size(), 1);
  EXPECT_EQ(network->paths[0]->getHalfedgeList().size(), 1);
}

// ============================================================
// =============== Piecewise Dijkstra Lollipop Removal
// ============================================================
namespace {
std::tuple<std::unique_ptr<ManifoldSurfaceMesh>, std::unique_ptr<VertexPositionGeometry>> buildLollipopTestMesh() {
  std::vector<Vector3> verts = {
		{0, 1, 0},
		{1, 0, 0},
		{2, 1, 0},
		{1, 2, -100}, //wont shorten over these guys
		{1,1, 100},   //

		{3, 0, 0},
		{4, 1, 0},
		{3, 2, -100}, //wont shorten over these guys
		{3,1, 100},   //

		{2, 2, 0},
		{1, 3, 10},
		{3, 3, 10},
	};

  std::vector<std::vector<size_t>> faces = {
		{0, 1, 4},
		{1, 2, 4},
		{2, 3, 4},
		{3, 0, 4},

		{2, 5, 8},
		{5, 6, 8},
		{6, 7, 8},
		{7, 2, 8},

		{3,2,9},
		{3,9,10},

		{9,2,7},
		{9,7,11},

		{10,9,11}
	};
  return makeManifoldSurfaceMeshAndGeometry(faces, verts);
}
} // namespace
TEST_F(FlipGeodesicSuite, SingleLollipop) {
  std::unique_ptr<ManifoldSurfaceMesh> meshPtr;
  std::unique_ptr<VertexPositionGeometry> geomPtr;
  std::tie(meshPtr, geomPtr) = buildLollipopTestMesh();
  ManifoldSurfaceMesh& mesh = *meshPtr;
  VertexPositionGeometry& geom = *geomPtr;

	// single edge overlap, then lollipop loop
  std::vector<Vertex> path = {mesh.vertex(1), mesh.vertex(9), mesh.vertex(10), mesh.vertex(11), mesh.vertex(9), mesh.vertex(5)};
  std::unique_ptr<FlipEdgeNetwork> network =
      FlipEdgeNetwork::constructFromPiecewiseDijkstraPath(mesh, geom, path, false);

	network->iterativeShorten();

  ASSERT_EQ(network->paths.size(), 1);
  EXPECT_EQ(network->paths[0]->getHalfedgeList().size(), 2);
}

TEST_F(FlipGeodesicSuite, LollipopsNotReducedIfMarked) {
  std::unique_ptr<ManifoldSurfaceMesh> meshPtr;
  std::unique_ptr<VertexPositionGeometry> geomPtr;
  std::tie(meshPtr, geomPtr) = buildLollipopTestMesh();
  ManifoldSurfaceMesh& mesh = *meshPtr;
  VertexPositionGeometry& geom = *geomPtr;

	// single edge overlap, then lollipop loop
  std::vector<Vertex> path = {mesh.vertex(1), mesh.vertex(9), mesh.vertex(10), mesh.vertex(11), mesh.vertex(9), mesh.vertex(5)};

  std::vector<Halfedge> halfedges;

	//copied from piecewisedijkstra internals
  for (size_t i = 0; i < path.size() - 1; i++) {
    Vertex vA = path[i];
    Vertex vB = path[i + 1];
    std::vector<Halfedge> dijkstraPath = shortestEdgePath(geom, vA, vB);
    halfedges.insert(halfedges.end(), dijkstraPath.begin(), dijkstraPath.end());
	}

	//Loop 2->9->10->11->2 will be shortened 2->9->11->9->2.  Typically, it would shorten 9->11->9 to just 9, and then shorten 2->9->2 to just 2.
	//However, if we mark 9, only the FIRST shorten should happen, since the second one would remove a marked vertex from the path
  VertexData<bool> extraMark(geom.mesh, false);
	extraMark[mesh.vertex(9)] = true;

  std::unique_ptr<FlipEdgeNetwork> network( new FlipEdgeNetwork(mesh, geom, {halfedges}, extraMark));

	network->iterativeShorten();

  ASSERT_EQ(network->paths.size(), 1);
	//i.e. 0->1->2->1->3
  EXPECT_EQ(network->paths[0]->getHalfedgeList().size(), 4);
}

TEST_F(FlipGeodesicSuite, LollipopRespectsNIterations) {
  std::unique_ptr<ManifoldSurfaceMesh> meshPtr;
  std::unique_ptr<VertexPositionGeometry> geomPtr;
  std::tie(meshPtr, geomPtr) = buildLollipopTestMesh();
  ManifoldSurfaceMesh& mesh = *meshPtr;
  VertexPositionGeometry& geom = *geomPtr;

	// single edge overlap, then lollipop loop
  std::vector<Vertex> path = {mesh.vertex(1), mesh.vertex(9), mesh.vertex(10), mesh.vertex(11), mesh.vertex(9), mesh.vertex(5)};
  std::unique_ptr<FlipEdgeNetwork> network =
      FlipEdgeNetwork::constructFromPiecewiseDijkstraPath(mesh, geom, path, false);

	network->iterativeShorten(2);

  ASSERT_EQ(network->paths.size(), 1);
	// Expect that we have only shortened the loop a the top, not the overlapped edge
  EXPECT_EQ(network->paths[0]->getHalfedgeList().size(), 4);
}

TEST_F(FlipGeodesicSuite, LollipopContributesToNIterations) {
  std::unique_ptr<ManifoldSurfaceMesh> meshPtr;
  std::unique_ptr<VertexPositionGeometry> geomPtr;
  std::tie(meshPtr, geomPtr) = buildLollipopTestMesh();
  ManifoldSurfaceMesh& mesh = *meshPtr;
  VertexPositionGeometry& geom = *geomPtr;

  std::vector<Vertex> path = {mesh.vertex(1), mesh.vertex(9), mesh.vertex(10), mesh.vertex(11), mesh.vertex(9), mesh.vertex(5)};
  std::unique_ptr<FlipEdgeNetwork> network =
      FlipEdgeNetwork::constructFromPiecewiseDijkstraPath(mesh, geom, path, false);

	// Im not super sure why this needs 5 steps? After 4 steps there are 3 edges, which doesn't really make sense to me
	// TODO: construct a better test for this item
	network->iterativeShorten(3);

  ASSERT_EQ(network->paths.size(), 1);
	//i.e. we actually shorten when given enough allotted iterations
  EXPECT_EQ(network->paths[0]->getHalfedgeList().size(), 2);
}

TEST_F(FlipGeodesicSuite, LollipopRespectsMaxLengthDecrease) {
  std::unique_ptr<ManifoldSurfaceMesh> meshPtr;
  std::unique_ptr<VertexPositionGeometry> geomPtr;
  std::tie(meshPtr, geomPtr) = buildLollipopTestMesh();
  ManifoldSurfaceMesh& mesh = *meshPtr;
  VertexPositionGeometry& geom = *geomPtr;

	// single edge overlap, then lollipop loop
  std::vector<Vertex> path = {mesh.vertex(1), mesh.vertex(9), mesh.vertex(10), mesh.vertex(11), mesh.vertex(9), mesh.vertex(5)};
  std::unique_ptr<FlipEdgeNetwork> network =
      FlipEdgeNetwork::constructFromPiecewiseDijkstraPath(mesh, geom, path, false);

	network->iterativeShorten(INVALID_IND, 0.5);

  ASSERT_EQ(network->paths.size(), 1);
	// Expect that we have only shortened the loop at the top, not the overlapped edge
  EXPECT_EQ(network->paths[0]->getHalfedgeList().size(), 4);
}
