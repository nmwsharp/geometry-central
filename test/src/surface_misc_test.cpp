#include "geometrycentral/surface/meshio.h"
#include "geometrycentral/surface/quadric_error_simplification.h"
#include "geometrycentral/surface/simple_polygon_mesh.h"

#include "load_test_meshes.h"

#include "gtest/gtest.h"

#include <cmath>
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

// ============================================================
// =============== Quadric error simplification tests
// ============================================================

TEST(QuadricSuite, WellConditionedMatchesQRAndMinimizesCost) {
  Eigen::Matrix3d A;
  A << 4.0, 1.2, -0.5, 1.2, 5.0, 0.8, -0.5, 0.8, 3.5;
  Eigen::Vector3d b(-3.0, 7.0, -2.5);
  double c = 42.0;

  Quadric q(A, b, c);
  Eigen::Vector3d p = q.optimalPoint();
  Eigen::Vector3d ref = -A.colPivHouseholderQr().solve(b);

  EXPECT_NEAR((p - ref).norm(), 0.0, 1e-12);
  EXPECT_NEAR((A * p + b).norm(), 0.0, 1e-12);

  double refCost = p.dot(A * p) + 2.0 * b.dot(p) + c;
  EXPECT_NEAR(q.cost(p), refCost, 1e-12);

  // Garland-Heckbert optimality: moving away from p increases cost for SPD A
  Eigen::Vector3d delta(0.1, -0.2, 0.15);
  EXPECT_GT(q.cost(p + delta), q.cost(p));
}

TEST(QuadricSuite, NonSymmetricAndIllConditionedFallbackToQR) {
  // Non-symmetric matrix
  Eigen::Matrix3d Ans;
  Ans << 3.0, 1.0, 0.2, -0.4, 2.0, 0.5, 0.1, -0.2, 4.0;
  Eigen::Vector3d b(1.0, -2.0, 3.0);
  Quadric qns(Ans, b, 5.0);
  Eigen::Vector3d refNs = -Ans.colPivHouseholderQr().solve(b);
  EXPECT_NEAR((qns.optimalPoint() - refNs).norm(), 0.0, 1e-12);
  Eigen::Vector3d v(0.5, -1.5, 2.0);
  EXPECT_NEAR(qns.cost(v), v.dot(Ans * v) + 2.0 * b.dot(v) + 5.0, 1e-12);

  // Rank-1 planar quadric (singular)
  Eigen::Vector3d n(1.0, 2.0, 3.0);
  n.normalize();
  Eigen::Vector3d pt(0.5, -0.25, 1.0);
  double d = -n.dot(pt);
  Quadric qPlane(n * n.transpose(), d * n, d * d);
  Eigen::Vector3d pPlane = qPlane.optimalPoint();
  Eigen::Vector3d refPlane = -(n * n.transpose()).colPivHouseholderQr().solve(d * n);
  EXPECT_TRUE(pPlane.array().isFinite().all());
  EXPECT_NEAR((pPlane - refPlane).norm(), 0.0, 1e-12);

  // Rank-2 crease quadric (two orthogonal planes, singular)
  Eigen::Vector3d n1(1.0, 0.0, 0.0), n2(0.0, 1.0, 0.0);
  Eigen::Matrix3d Acre = n1 * n1.transpose() + n2 * n2.transpose();
  Eigen::Vector3d bCre(-2.0, 3.0, 0.0);
  Quadric qCre(Acre, bCre, 13.0);
  Eigen::Vector3d refCre = -Acre.colPivHouseholderQr().solve(bCre);
  EXPECT_NEAR((qCre.optimalPoint() - refCre).norm(), 0.0, 1e-12);

  // Near-singular ill-conditioned symmetric matrix (det / scale^3 = 1e-12 < 1e-8)
  Eigen::Matrix3d Aill = Eigen::Vector3d(1.0, 1.0, 1e-12).asDiagonal();
  Eigen::Vector3d bill(-1.0, 2.0, -1e-12);
  Quadric qIll(Aill, bill, 0.0);
  Eigen::Vector3d refIll = -Aill.colPivHouseholderQr().solve(bill);
  EXPECT_NEAR((qIll.optimalPoint() - refIll).norm(), 0.0, 1e-12);

  // Extreme-scale symmetric matrices (must not overflow or underflow det)
  for (double s : {1e-120, 1e120, 0.0}) {
    Eigen::Matrix3d As = Eigen::Matrix3d::Identity() * s;
    Eigen::Vector3d bs = Eigen::Vector3d(1.0, -2.0, 3.0) * (s == 0.0 ? 0.0 : s);
    Quadric qs(As, bs, 0.0);
    Eigen::Vector3d ps = qs.optimalPoint();
    Eigen::Vector3d refs = -As.colPivHouseholderQr().solve(bs);
    EXPECT_EQ(ps.array().isFinite().all(), refs.array().isFinite().all());
    if (s != 0.0) {
      EXPECT_NEAR((ps - refs).norm(), 0.0, 1e-12);
    }
  }
}

TEST(QuadricSuite, SimplifySpotPreservesValidity) {
  auto loaded = readManifoldSurfaceMesh(std::string(GC_TEST_ASSETS_ABS_PATH) + "/spot.ply");
  ManifoldSurfaceMesh& mesh = *std::get<0>(loaded);
  VertexPositionGeometry& geo = *std::get<1>(loaded);
  size_t origFaces = mesh.nFaces();

  quadricErrorSimplify(mesh, geo, 1e-4);
  EXPECT_LT(mesh.nFaces(), origFaces);
  EXPECT_GT(mesh.nFaces(), 0u);
  mesh.validateConnectivity();
  for (Vertex v : mesh.vertices()) {
    EXPECT_TRUE(std::isfinite(geo.inputVertexPositions[v].x));
    EXPECT_TRUE(std::isfinite(geo.inputVertexPositions[v].y));
    EXPECT_TRUE(std::isfinite(geo.inputVertexPositions[v].z));
  }
}
