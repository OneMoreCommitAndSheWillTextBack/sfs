#include "LinearSolver3D.hpp"

#include <Eigen/IterativeLinearSolvers>
#include <Eigen/Sparse>
#include <Eigen/SparseCholesky>
#include <stdexcept>

#if defined(SFS_HAS_HYPRE) && SFS_HAS_HYPRE
#include <mpi.h>

#include <mutex>

extern "C" {
using HYPRE_Int = int;
using HYPRE_BigInt = int;
using HYPRE_Real = double;
using HYPRE_Complex = double;

struct hypre_Solver_struct;
struct hypre_IJMatrix_struct;
struct hypre_IJVector_struct;
struct hypre_ParCSRMatrix_struct;
struct hypre_ParVector_struct;

using HYPRE_Solver = hypre_Solver_struct*;
using HYPRE_IJMatrix = hypre_IJMatrix_struct*;
using HYPRE_IJVector = hypre_IJVector_struct*;
using HYPRE_ParCSRMatrix = hypre_ParCSRMatrix_struct*;
using HYPRE_ParVector = hypre_ParVector_struct*;
using HYPRE_PtrToParSolverFcn =
    HYPRE_Int (*)(HYPRE_Solver, HYPRE_ParCSRMatrix, HYPRE_ParVector, HYPRE_ParVector);

constexpr HYPRE_Int kHypreParCSR = 5555;

HYPRE_Int HYPRE_Initialized(void);
HYPRE_Int HYPRE_Initialize(void);

HYPRE_Int HYPRE_IJMatrixCreate(MPI_Comm,
                               HYPRE_BigInt,
                               HYPRE_BigInt,
                               HYPRE_BigInt,
                               HYPRE_BigInt,
                               HYPRE_IJMatrix*);
HYPRE_Int HYPRE_IJMatrixSetObjectType(HYPRE_IJMatrix, HYPRE_Int);
HYPRE_Int HYPRE_IJMatrixSetRowSizes(HYPRE_IJMatrix, const HYPRE_Int*);
HYPRE_Int HYPRE_IJMatrixInitialize(HYPRE_IJMatrix);
HYPRE_Int HYPRE_IJMatrixSetValues(HYPRE_IJMatrix,
                                  HYPRE_Int,
                                  const HYPRE_Int*,
                                  const HYPRE_BigInt*,
                                  const HYPRE_BigInt*,
                                  const HYPRE_Complex*);
HYPRE_Int HYPRE_IJMatrixAssemble(HYPRE_IJMatrix);
HYPRE_Int HYPRE_IJMatrixGetObject(HYPRE_IJMatrix, void**);
HYPRE_Int HYPRE_IJMatrixDestroy(HYPRE_IJMatrix);

HYPRE_Int HYPRE_IJVectorCreate(MPI_Comm, HYPRE_BigInt, HYPRE_BigInt, HYPRE_IJVector*);
HYPRE_Int HYPRE_IJVectorSetObjectType(HYPRE_IJVector, HYPRE_Int);
HYPRE_Int HYPRE_IJVectorInitialize(HYPRE_IJVector);
HYPRE_Int HYPRE_IJVectorSetValues(HYPRE_IJVector,
                                  HYPRE_Int,
                                  const HYPRE_BigInt*,
                                  const HYPRE_Complex*);
HYPRE_Int HYPRE_IJVectorAssemble(HYPRE_IJVector);
HYPRE_Int HYPRE_IJVectorGetObject(HYPRE_IJVector, void**);
HYPRE_Int HYPRE_IJVectorGetValues(HYPRE_IJVector,
                                  HYPRE_Int,
                                  const HYPRE_BigInt*,
                                  HYPRE_Complex*);
HYPRE_Int HYPRE_IJVectorDestroy(HYPRE_IJVector);

HYPRE_Int HYPRE_BoomerAMGCreate(HYPRE_Solver*);
HYPRE_Int HYPRE_BoomerAMGDestroy(HYPRE_Solver);
HYPRE_Int HYPRE_BoomerAMGSetPrintLevel(HYPRE_Solver, HYPRE_Int);
HYPRE_Int HYPRE_BoomerAMGSetCoarsenType(HYPRE_Solver, HYPRE_Int);
HYPRE_Int HYPRE_BoomerAMGSetInterpType(HYPRE_Solver, HYPRE_Int);
HYPRE_Int HYPRE_BoomerAMGSetStrongThreshold(HYPRE_Solver, HYPRE_Real);
HYPRE_Int HYPRE_BoomerAMGSetRelaxType(HYPRE_Solver, HYPRE_Int);
HYPRE_Int HYPRE_BoomerAMGSetNumSweeps(HYPRE_Solver, HYPRE_Int);
HYPRE_Int HYPRE_BoomerAMGSetTol(HYPRE_Solver, HYPRE_Real);
HYPRE_Int HYPRE_BoomerAMGSetMaxIter(HYPRE_Solver, HYPRE_Int);
HYPRE_Int HYPRE_BoomerAMGSetup(HYPRE_Solver, HYPRE_ParCSRMatrix, HYPRE_ParVector, HYPRE_ParVector);
HYPRE_Int HYPRE_BoomerAMGSolve(HYPRE_Solver, HYPRE_ParCSRMatrix, HYPRE_ParVector, HYPRE_ParVector);

HYPRE_Int HYPRE_ParCSRPCGCreate(MPI_Comm, HYPRE_Solver*);
HYPRE_Int HYPRE_ParCSRPCGDestroy(HYPRE_Solver);
HYPRE_Int HYPRE_ParCSRPCGSetTol(HYPRE_Solver, HYPRE_Real);
HYPRE_Int HYPRE_ParCSRPCGSetMaxIter(HYPRE_Solver, HYPRE_Int);
HYPRE_Int HYPRE_ParCSRPCGSetTwoNorm(HYPRE_Solver, HYPRE_Int);
HYPRE_Int HYPRE_ParCSRPCGSetPrintLevel(HYPRE_Solver, HYPRE_Int);
HYPRE_Int HYPRE_ParCSRPCGSetPrecond(HYPRE_Solver,
                                    HYPRE_PtrToParSolverFcn,
                                    HYPRE_PtrToParSolverFcn,
                                    HYPRE_Solver);
HYPRE_Int HYPRE_ParCSRPCGSetup(HYPRE_Solver, HYPRE_ParCSRMatrix, HYPRE_ParVector, HYPRE_ParVector);
HYPRE_Int HYPRE_ParCSRPCGSolve(HYPRE_Solver, HYPRE_ParCSRMatrix, HYPRE_ParVector, HYPRE_ParVector);
HYPRE_Int HYPRE_ParCSRPCGGetNumIterations(HYPRE_Solver, HYPRE_Int*);
}  // extern "C"
#endif

namespace sfs::fdm {

bool has_hypre_backend() {
#if defined(SFS_HAS_HYPRE) && SFS_HAS_HYPRE
  return true;
#else
  return false;
#endif
}

std::size_t solve_spd_system_3d(const FlatCSRSystem& sys,
                                const FDMConfig& config,
                                std::vector<double>& out_u) {
  const int n = sys.num_rows;
  out_u.assign(static_cast<std::size_t>(n), 0.0);
  if (n <= 0) {
    return 0;
  }

  LinearSolver3D chosen = config.solver_3d;
  if (chosen == LinearSolver3D::AUTO) {
    chosen = has_hypre_backend() ? LinearSolver3D::HYPRE_AMG_PCG : LinearSolver3D::EIGEN_ICCG;
  }

#if defined(SFS_HAS_HYPRE) && SFS_HAS_HYPRE
  if (chosen == LinearSolver3D::HYPRE_AMG_PCG) {
    static std::once_flag init_once;
    std::call_once(init_once, []() {
      int mpi_inited = 0;
      MPI_Initialized(&mpi_inited);
      if (!mpi_inited) {
        MPI_Init(nullptr, nullptr);
      }
      if (!HYPRE_Initialized()) {
        HYPRE_Initialize();
      }
    });

    MPI_Comm comm = MPI_COMM_SELF;
    const HYPRE_BigInt ilower = 0;
    const HYPRE_BigInt iupper = n - 1;

    HYPRE_IJMatrix ij_A = nullptr;
    HYPRE_IJMatrixCreate(comm, ilower, iupper, ilower, iupper, &ij_A);
    HYPRE_IJMatrixSetObjectType(ij_A, kHypreParCSR);
    HYPRE_IJMatrixSetRowSizes(ij_A, sys.row_nnz.data());
    HYPRE_IJMatrixInitialize(ij_A);
    HYPRE_IJMatrixSetValues(ij_A, n, sys.row_nnz.data(), sys.row_indices.data(), sys.cols.data(),
                            sys.vals.data());
    HYPRE_IJMatrixAssemble(ij_A);

    void* obj_A = nullptr;
    HYPRE_IJMatrixGetObject(ij_A, &obj_A);
    auto par_A = static_cast<HYPRE_ParCSRMatrix>(obj_A);

    HYPRE_IJVector ij_b = nullptr;
    HYPRE_IJVector ij_x = nullptr;
    HYPRE_IJVectorCreate(comm, ilower, iupper, &ij_b);
    HYPRE_IJVectorSetObjectType(ij_b, kHypreParCSR);
    HYPRE_IJVectorInitialize(ij_b);
    HYPRE_IJVectorSetValues(ij_b, n, sys.row_indices.data(), sys.rhs.data());
    HYPRE_IJVectorAssemble(ij_b);

    HYPRE_IJVectorCreate(comm, ilower, iupper, &ij_x);
    HYPRE_IJVectorSetObjectType(ij_x, kHypreParCSR);
    HYPRE_IJVectorInitialize(ij_x);
    HYPRE_IJVectorSetValues(ij_x, n, sys.row_indices.data(), out_u.data());
    HYPRE_IJVectorAssemble(ij_x);

    void* obj_b = nullptr;
    void* obj_x = nullptr;
    HYPRE_IJVectorGetObject(ij_b, &obj_b);
    HYPRE_IJVectorGetObject(ij_x, &obj_x);
    auto par_b = static_cast<HYPRE_ParVector>(obj_b);
    auto par_x = static_cast<HYPRE_ParVector>(obj_x);

    HYPRE_Solver amg = nullptr;
    HYPRE_BoomerAMGCreate(&amg);
    HYPRE_BoomerAMGSetPrintLevel(amg, 0);
    HYPRE_BoomerAMGSetCoarsenType(amg, 10);
    HYPRE_BoomerAMGSetInterpType(amg, 6);
    HYPRE_BoomerAMGSetStrongThreshold(amg, 0.5);
    HYPRE_BoomerAMGSetRelaxType(amg, 6);
    HYPRE_BoomerAMGSetNumSweeps(amg, 1);
    HYPRE_BoomerAMGSetTol(amg, 0.0);
    HYPRE_BoomerAMGSetMaxIter(amg, 1);

    HYPRE_Solver pcg = nullptr;
    HYPRE_ParCSRPCGCreate(comm, &pcg);
    HYPRE_ParCSRPCGSetTwoNorm(pcg, 1);
    HYPRE_ParCSRPCGSetTol(pcg, config.rtol);
    HYPRE_ParCSRPCGSetMaxIter(pcg, config.max_iters);
    HYPRE_ParCSRPCGSetPrintLevel(pcg, 0);
    HYPRE_ParCSRPCGSetPrecond(pcg, HYPRE_BoomerAMGSolve, HYPRE_BoomerAMGSetup, amg);

    HYPRE_ParCSRPCGSetup(pcg, par_A, par_b, par_x);
    HYPRE_ParCSRPCGSolve(pcg, par_A, par_b, par_x);

    HYPRE_Int num_iters = 0;
    HYPRE_ParCSRPCGGetNumIterations(pcg, &num_iters);
    HYPRE_IJVectorGetValues(ij_x, n, sys.row_indices.data(), out_u.data());

    HYPRE_ParCSRPCGDestroy(pcg);
    HYPRE_BoomerAMGDestroy(amg);
    HYPRE_IJVectorDestroy(ij_x);
    HYPRE_IJVectorDestroy(ij_b);
    HYPRE_IJMatrixDestroy(ij_A);
    return static_cast<std::size_t>(num_iters);
  }
#else
  if (chosen == LinearSolver3D::HYPRE_AMG_PCG) {
    throw std::runtime_error("sfs::fdm: HYPRE backend requested, but SFS_HAS_HYPRE=0");
  }
#endif

  // Eigen 稀疏求解分支 (EIGEN_ICCG / EIGEN_LDLT)
  std::vector<Eigen::Triplet<double>> triplets;
  triplets.reserve(sys.vals.size());
  std::size_t cursor = 0;
  for (int row = 0; row < n; ++row) {
    const int cnt = sys.row_nnz[static_cast<std::size_t>(row)];
    for (int m = 0; m < cnt; ++m, ++cursor) {
      triplets.emplace_back(row, sys.cols[cursor], sys.vals[cursor]);
    }
  }

  Eigen::SparseMatrix<double> A(n, n);
  A.setFromTriplets(triplets.begin(), triplets.end());
  Eigen::Map<const Eigen::VectorXd> rhs(sys.rhs.data(), n);
  Eigen::VectorXd u = Eigen::VectorXd::Zero(n);
  std::size_t iters = 1;

  if (chosen == LinearSolver3D::EIGEN_LDLT) {
    Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> ldlt;
    ldlt.compute(A);
    if (ldlt.info() != Eigen::Success) {
      throw std::runtime_error("sfs::fdm::solve_spd_system_3d(): SimplicialLDLT failed");
    }
    u = ldlt.solve(rhs);
  } else {
    Eigen::ConjugateGradient<Eigen::SparseMatrix<double>,
                             Eigen::Lower | Eigen::Upper,
                             Eigen::IncompleteCholesky<double>>
        iccg;
    iccg.setTolerance(config.rtol);
    iccg.setMaxIterations(config.max_iters);
    iccg.compute(A);
    if (iccg.info() == Eigen::Success) {
      u = iccg.solve(rhs);
      iters = static_cast<std::size_t>(iccg.iterations());
    }
    if (iccg.info() != Eigen::Success) {
      Eigen::ConjugateGradient<Eigen::SparseMatrix<double>,
                               Eigen::Lower | Eigen::Upper,
                               Eigen::DiagonalPreconditioner<double>>
          diag_cg;
      diag_cg.setTolerance(config.rtol);
      diag_cg.setMaxIterations(config.max_iters * 8);
      diag_cg.compute(A);
      u = diag_cg.solve(rhs);
      if (diag_cg.info() != Eigen::Success) {
        throw std::runtime_error("sfs::fdm::solve_spd_system_3d(): ConjugateGradient failed");
      }
      iters = static_cast<std::size_t>(diag_cg.iterations());
    }
  }

  for (int i = 0; i < n; ++i) {
    out_u[static_cast<std::size_t>(i)] = u[i];
  }
  return iters;
}

}  // namespace sfs::fdm
