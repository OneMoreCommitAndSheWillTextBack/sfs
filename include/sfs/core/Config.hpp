#pragma once

#include <concepts>
#include <cstddef>
#include <cstdint>
#include <string>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

#include "sfs/core/Status.hpp"

namespace sfs {

namespace fdm {
struct FDM2DConfig;
struct FDM3DConfig;
}  // namespace fdm

namespace frw {
struct FRWCompileConfig;
struct FRWSolveConfig;
}  // namespace frw

/**
 * 语义化精度/速度预设档位
 */
enum class AccuracyPreset : std::uint8_t {
  Fast = 0,
  Balanced = 1,
  Signoff = 2
};

Status parse_accuracy_preset(std::string_view text, AccuracyPreset& out) noexcept;
std::string_view accuracy_preset_name(AccuracyPreset preset) noexcept;

/**
 * 零外部依赖安全参数值容器（支持 C++ 整数到浮点安全拓宽，杜绝 std::any 类型强转隐患与指针隐式转 bool 陷阱）
 */
class ParamValue {
 public:
  using Storage = std::variant<bool, std::int64_t, std::uint64_t, double, std::string>;

  ParamValue() noexcept : _storage(false) {}

  template <std::same_as<bool> T>
  ParamValue(T v) noexcept : _storage(v) {}

  template <std::signed_integral T>
    requires(!std::same_as<T, bool>)
  ParamValue(T v) noexcept : _storage(static_cast<std::int64_t>(v)) {}

  template <std::unsigned_integral T>
    requires(!std::same_as<T, bool>)
  ParamValue(T v) noexcept : _storage(static_cast<std::uint64_t>(v)) {}

  template <std::floating_point T>
  ParamValue(T v) noexcept : _storage(static_cast<double>(v)) {}

  ParamValue(const char* s) : _storage(s != nullptr ? std::string(s) : std::string()) {}
  ParamValue(std::string_view s) : _storage(std::string(s)) {}
  ParamValue(std::string s) noexcept : _storage(std::move(s)) {}

  const Storage& storage() const noexcept { return _storage; }
  std::string_view type_name() const noexcept;
  std::string format() const;

  Status try_as_bool(std::string_view key, bool& out) const noexcept;
  Status try_as_int(std::string_view key, int& out) const noexcept;
  Status try_as_int64(std::string_view key, std::int64_t& out) const noexcept;
  Status try_as_uint64(std::string_view key, std::uint64_t& out) const noexcept;
  Status try_as_size_t(std::string_view key, std::size_t& out) const noexcept;
  Status try_as_double(std::string_view key, double& out) const noexcept;
  Status try_as_string(std::string_view key, std::string& out) const noexcept;

  bool operator==(const ParamValue&) const = default;

 private:
  Storage _storage;
};

using ParamEntry = std::pair<std::string, ParamValue>;
using ParamTable = std::vector<ParamEntry>;

/**
 * 公共硬件并发执行策略（所有求解器共享）
 *   - num_threads == 1 : 默认单线程执行（嵌入多线程宿主 RC 工具时傻瓜式防嵌套抢核与超售）
 *   - num_threads == 0 : 自动检测并使用当前环境全部可用 OpenMP 线程
 *   - num_threads >  1 : 显式指定并行线程数
 */
struct ExecutionConfig {
  int num_threads = 1;

  int resolve_threads() const noexcept;
  Status check() const noexcept;
  void validate() const { ensure_ok(check()); }

  constexpr bool operator==(const ExecutionConfig&) const = default;
};

/**
 * 统一表格驱动配置总工厂（支持默认构建、预设档位加载与 {{key, val}, ...} 键值覆盖）
 */
struct ConfigBuilder {
  static fdm::FDM2DConfig fdm2d(const ParamTable& table = {});
  static fdm::FDM3DConfig fdm3d(const ParamTable& table = {});
  static frw::FRWCompileConfig frw_compile(const ParamTable& table = {});
  static frw::FRWSolveConfig frw_solve(const ParamTable& table = {});

  static Status try_fdm2d(const ParamTable& table, fdm::FDM2DConfig& out) noexcept;
  static Status try_fdm3d(const ParamTable& table, fdm::FDM3DConfig& out) noexcept;
  static Status try_frw_compile(const ParamTable& table, frw::FRWCompileConfig& out) noexcept;
  static Status try_frw_solve(const ParamTable& table, frw::FRWSolveConfig& out) noexcept;
};

}  // namespace sfs
