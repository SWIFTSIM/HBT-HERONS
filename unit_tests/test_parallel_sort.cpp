#include <algorithm>
#include <numeric>
#include <random>
#include <vector>

#include "parallel_sort.h"
#include "verify.h"

/* ParallelSortByKey must give the same result as std::stable_sort for any
 * size and thread count: unique keys, repeated keys, negative keys, keys that
 * need every radix pass, a narrow key range and input that is already
 * sorted. */
struct Item_t
{
  long long key;
  long long payload;
  Item_t(){};
};

static void check(std::vector<Item_t> items)
{
  auto by_key = [](const Item_t &a, const Item_t &b) { return a.key < b.key; };
  std::vector<Item_t> expected = items;
  std::stable_sort(expected.begin(), expected.end(), by_key);
  std::vector<Item_t> with_spare = items, spare(7);
  ParallelSortByKey(items, [](const Item_t &item) { return item.key; });
  ParallelSortByKey(with_spare, [](const Item_t &item) { return item.key; }, &spare);
  verify(items.size() == expected.size());
  verify(with_spare.size() == expected.size());
  for (std::size_t i = 0; i < items.size(); i++)
    verify(with_spare[i].key == expected[i].key && with_spare[i].payload == expected[i].payload);
  for (std::size_t i = 0; i < items.size(); i++)
  {
    verify(items[i].key == expected[i].key);
    verify(items[i].payload == expected[i].payload);
  }
}

int main(int argc, char *argv[])
{
  std::mt19937_64 rng(12345);

  for (std::size_t n : {0UL, 1UL, 17UL, 99999UL, 100000UL, 250001UL, 1000003UL})
  {
    for (int nthreads : {1, 2, 3, 4, 7})
    {
#ifdef _OPENMP
      omp_set_num_threads(nthreads);
#endif
      std::vector<Item_t> items(n);

      /* Unique shuffled keys, some negative. */
      std::vector<long long> keys(n);
      std::iota(keys.begin(), keys.end(), -(long long)n / 2);
      std::shuffle(keys.begin(), keys.end(), rng);
      for (std::size_t i = 0; i < n; i++)
      {
        items[i].key = keys[i];
        items[i].payload = i;
      }
      check(items);

      /* Already sorted. */
      std::sort(items.begin(), items.end(), [](const Item_t &a, const Item_t &b) { return a.key < b.key; });
      check(items);

      /* Many repeats in a narrow range. */
      for (std::size_t i = 0; i < n; i++)
        items[i].key = (long long)(rng() % 50) - 25;
      check(items);

      /* Keys spread over the whole 64-bit range. */
      for (std::size_t i = 0; i < n; i++)
        items[i].key = (long long)rng();
      check(items);

      /* All keys equal. */
      for (std::size_t i = 0; i < n; i++)
        items[i].key = 42;
      check(items);
    }
  }
  return 0;
}
