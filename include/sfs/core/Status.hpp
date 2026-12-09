#pragma once

#include <cstdint>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

namespace sfs {

enum class ErrorCode : std::uint32_t {
  Ok = 0,
  InvalidGeometry,      // 导体为空、包围盒上下界反转 (xr <= xl) 等几何非法
  InvalidDielectric,    // 介电常数 <= 0 或层厚 <= 0
  InvalidBoundary,      // 显式求解域非法、导体越出封闭边界、周期边界未成对
  InvalidConfig,        // 未知配置 key、类型不兼容、数值越界
  UnsupportedFeature,   // 当前求解器暂不支持 Scene 中启用的高级物理特性
  IndexOutOfRange,      // master_id / cond_id / band_id 越界
  UninitializedState,   // 对空 CompiledScene 或未绑定场景调用求解
  BackendUnavailable,   // 请求了未编译进来的后端 (如 SFS_HAS_HYPRE=0 时强行指定 HYPRE)
  NumericalBreakdown    // 稀疏直接分解失败或线性系统奇异崩溃
};

std::string_view error_code_name(ErrorCode code) noexcept;

struct Status {
  ErrorCode code = ErrorCode::Ok;
  std::string message;

  Status() noexcept = default;
  Status(ErrorCode code_, std::string message_)
      : code(code_), message(std::move(message_)) {}

  constexpr bool ok() const noexcept { return code == ErrorCode::Ok; }
  constexpr explicit operator bool() const noexcept { return ok(); }

  static Status success() noexcept { return {}; }
  static Status error(ErrorCode c, std::string msg) { return Status(c, std::move(msg)); }
};

class InvalidArgumentError : public std::invalid_argument {
 public:
  InvalidArgumentError(ErrorCode code, const std::string& msg)
      : std::invalid_argument(msg), _code(code) {}
  ErrorCode error_code() const noexcept { return _code; }

 private:
  ErrorCode _code;
};

class OutOfRangeError : public std::out_of_range {
 public:
  OutOfRangeError(ErrorCode code, const std::string& msg)
      : std::out_of_range(msg), _code(code) {}
  ErrorCode error_code() const noexcept { return _code; }

 private:
  ErrorCode _code;
};

class LogicStateError : public std::logic_error {
 public:
  LogicStateError(ErrorCode code, const std::string& msg)
      : std::logic_error(msg), _code(code) {}
  ErrorCode error_code() const noexcept { return _code; }

 private:
  ErrorCode _code;
};

class RuntimeSolverError : public std::runtime_error {
 public:
  RuntimeSolverError(ErrorCode code, const std::string& msg)
      : std::runtime_error(msg), _code(code) {}
  ErrorCode error_code() const noexcept { return _code; }

 private:
  ErrorCode _code;
};

[[noreturn]] void throw_status_error(const Status& status);

inline void ensure_ok(const Status& status) {
  if (!status.ok()) {
    throw_status_error(status);
  }
}

}  // namespace sfs
