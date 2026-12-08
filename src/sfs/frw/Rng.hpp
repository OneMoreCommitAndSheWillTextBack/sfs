#pragma once

#include <cstdint>
#include <stdexcept>

namespace sfs::frw {

class Rng {
 public:
  explicit Rng(std::uint64_t base_seed = 20261207ULL, std::uint64_t stream_id = 0ULL) {
    // 利用 SplitMix64 将 (base_seed, stream_id) 混合展开为 256-bit 非零初始状态
    std::uint64_t z = base_seed ^ (stream_id * 0x9E3779B97F4A7C15ULL);
    for (int i = 0; i < 4; ++i) {
      _s[i] = splitmix64(z);
    }
  }

  // 生成 64 位无符号均匀随机整数 (Xoshiro256** 核心状态转移)
  std::uint64_t next_u64() {
    const std::uint64_t result = rotl(_s[1] * 5ULL, 7) * 9ULL;
    const std::uint64_t t = _s[1] << 17;
    _s[2] ^= _s[0];
    _s[3] ^= _s[1];
    _s[1] ^= _s[2];
    _s[0] ^= _s[3];
    _s[2] ^= t;
    _s[3] = rotl(_s[3], 45);
    return result;
  }

  // 生成 [0.0, 1.0) 左闭右开区间上的标准双精度均匀随机数
  double uniform01() {
    return static_cast<double>(next_u64() >> 11) * (1.0 / 9007199254740992.0);
  }

  // 生成 [lo, hi) 区间上的均匀随机数
  double uniform(double lo, double hi) {
    return lo + (hi - lo) * uniform01();
  }

 private:
  static constexpr std::uint64_t rotl(std::uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
  }
    
  // 初始化随机种子
  static constexpr std::uint64_t splitmix64(std::uint64_t& x) {
    std::uint64_t z = (x += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
  }

  std::uint64_t _s[4]{};
};

}  // namespace sfs::frw
