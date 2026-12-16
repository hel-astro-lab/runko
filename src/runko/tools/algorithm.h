// Copyright 2026 - 2026, Miro Palmu, Joonas Nättilä and the runko contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <algorithm>
#include <array>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <iterator>
#include <numbers>
#include <ranges>
#include <vector>

namespace toolbox {

template<
  std::ranges::input_range A,
  std::ranges::random_access_range B,
  typename Eq = std::ranges::equal_to>
  requires std::ranges::sized_range<B> && std::indirect_equivalence_relation<
                                            Eq,
                                            std::ranges::iterator_t<A>,
                                            std::ranges::iterator_t<B>>
[[nodiscard]] constexpr bool
  same_elements(A&& a, B&& b, Eq eq = {})
{
  const std::size_t n = std::ranges::size(b);
  std::vector<bool> used(n, false);
  const auto b_first  = std::ranges::begin(b);
  std::size_t matched = 0;

  for(auto&& x: a) {
    auto unused = std::views::iota(std::size_t { 0 }, n) |
                  std::views::filter([&](const std::size_t j) { return !used[j]; });

    auto it = std::ranges::find_if(unused, [&](const std::size_t j) {
      return std::invoke(
        eq,
        x,
        b_first[static_cast<std::ranges::range_difference_t<B>>(j)]);
    });

    if(it == std::ranges::end(unused)) { return false; }

    used[*it] = true;
    ++matched;
  }
  return matched == n;
}

}  // namespace toolbox
