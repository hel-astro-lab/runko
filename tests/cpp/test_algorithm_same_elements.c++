// Copyright 2026 - 2026, Miro Palmu, Joonas Nättilä and the runko contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#include "runko/tools/algorithm.h"

#include <array>
#include <boost/ut.hpp>
#include <cctype>
#include <deque>
#include <list>
#include <string>
#include <vector>

namespace {
using namespace boost::ut;

// A type that supports == and nothing else: no <, no hash.
struct OnlyEq {
  int value;
  friend bool operator==(const OnlyEq&, const OnlyEq&) = default;
};

// Case-insensitive equivalence for strings.
struct IEquals {
  bool operator()(const std::string& x, const std::string& y) const
  { return std::ranges::equal(x, y, {}, ::tolower, ::tolower); }
};

const auto s = [] {
  "empty arrays"_test = [] {
    expect(toolbox::same_elements(std::vector<int> {}, std::vector<int> {}));
  };

  "single element"_test = [] {
    expect(toolbox::same_elements(std::vector { 7 }, std::vector { 7 }));
    expect(not toolbox::same_elements(std::vector { 7 }, std::vector { 8 }));
  };

  "identical order"_test = [] {
    expect(toolbox::same_elements(std::vector { 1, 2, 3 }, std::vector { 1, 2, 3 }));
  };

  "permutations"_test = [] {
    expect(toolbox::same_elements(std::vector { 1, 2, 3 }, std::vector { 3, 1, 2 }));
    expect(
      toolbox::same_elements(
        std::vector { 5, 4, 3, 2, 1 },
        std::vector { 1, 2, 3, 4, 5 }));
  };

  "different elements"_test = [] {
    expect(
      not toolbox::same_elements(std::vector { 1, 2, 3 }, std::vector { 1, 2, 4 }));
    expect(
      not toolbox::same_elements(std::vector { 1, 2, 3 }, std::vector { 4, 5, 6 }));
  };

  "duplicates"_test = [] {
    should("match when multiplicities agree") = [] {
      expect(toolbox::same_elements(std::vector { 1, 1, 2 }, std::vector { 1, 2, 1 }));
      expect(toolbox::same_elements(std::vector { 4, 4, 4 }, std::vector { 4, 4, 4 }));
    };
    should("fail when multiplicities differ") = [] {
      expect(
        not toolbox::same_elements(std::vector { 1, 1, 2 }, std::vector { 1, 2, 2 }));
      expect(
        not toolbox::same_elements(std::vector { 1, 1, 1 }, std::vector { 1, 2, 3 }));
      expect(
        not toolbox::same_elements(std::vector { 1, 2, 3 }, std::vector { 1, 1, 1 }));
    };
  };

  "result is symmetric"_test = [] {
    const std::vector a { 1, 1, 2, 3 };
    const std::vector b { 3, 1, 2, 2 };
    expect(toolbox::same_elements(a, b) == toolbox::same_elements(b, a));
  };

  "unequal lengths"_test = [] {
    expect(not toolbox::same_elements(std::vector { 1, 2 }, std::vector { 1, 2, 3 }));
    expect(not toolbox::same_elements(std::vector { 1, 2, 3 }, std::vector { 1, 2 }));
    expect(not toolbox::same_elements(std::vector<int> {}, std::vector { 1 }));
    expect(not toolbox::same_elements(std::vector { 1 }, std::vector<int> {}));
  };

  "type with only operator=="_test = [] {
    using V = std::vector<OnlyEq>;
    expect(
      toolbox::same_elements(V { { 1 }, { 2 }, { 2 } }, V { { 2 }, { 1 }, { 2 } }));
    expect(
      not toolbox::same_elements(V { { 1 }, { 2 }, { 2 } }, V { { 1 }, { 1 }, { 2 } }));
  };

  "strings"_test = [] {
    using V = std::vector<std::string>;
    expect(
      toolbox::same_elements(
        V { "apple", "pear", "fig" },
        V { "fig", "apple", "pear" }));
    expect(not toolbox::same_elements(V { "apple", "pear" }, V { "apple", "Pear" }));
  };

  "custom equivalence"_test = [] {
    using V = std::vector<std::string>;
    expect(
      toolbox::same_elements(V { "apple", "pear" }, V { "PEAR", "Apple" }, IEquals {}));
    expect(not toolbox::same_elements(
      V { "apple", "apple" },
      V { "APPLE", "pear" },
      IEquals {}));

    // Equivalence modulo 3: classes {0,3,6}, {1,4}, {2,5}.
    auto mod3 = [](int x, int y) { return x % 3 == y % 3; };
    expect(
      toolbox::same_elements(std::vector { 0, 1, 2 }, std::vector { 5, 3, 4 }, mod3));
    expect(not toolbox::same_elements(
      std::vector { 0, 3, 1 },
      std::vector { 6, 4, 4 },
      mod3));
  };

  "different range types"_test = [] {
    const std::list<int> l { 3, 1, 2 };  // input/bidirectional range for a
    const std::array<int, 3> arr { 1, 2, 3 };
    const std::deque<int> d { 2, 3, 1 };
    expect(toolbox::same_elements(l, arr));
    expect(toolbox::same_elements(l, d));
    expect(toolbox::same_elements(std::views::iota(1, 4), arr));
    expect(toolbox::same_elements(std::views::iota(1, 4) | std::views::reverse, d));
    expect(not toolbox::same_elements(std::views::iota(1, 5), arr));
  };

  "mixed element types"_test = [] {
    expect(
      toolbox::same_elements(
        std::vector<long> { 1, 2, 3 },
        std::vector<int> { 3, 2, 1 }));
  };

  "larger input"_test = [] {
    std::vector<int> a, b;
    for(int i = 0; i < 1000; ++i) a.push_back(i % 37);
    b = a;
    std::ranges::reverse(b);
    expect(toolbox::same_elements(a, b));
    b.back() = 100;
    expect(not toolbox::same_elements(a, b));
  };
};
}  // namespace

int
  main(int argc, const char** argv)
{
  [[maybe_unused]]
  const suite<"algorithm_toolbox::same_elements"> _ = s;
  return static_cast<int>(cfg<override>.run(run_cfg { .argc = argc, .argv = argv }));
}
