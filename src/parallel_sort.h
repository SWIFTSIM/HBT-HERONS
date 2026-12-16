#ifndef PARALLEL_SORT_H_INCLUDED
#define PARALLEL_SORT_H_INCLUDED

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <type_traits>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

/* Sorts a vector by an integer key with an OpenMP radix sort.
 *
 * Comparison sorts spend most of their time on mispredicted branches and on
 * moving whole elements around many times. Here nothing is compared and each
 * element is moved once:
 *
 *  1. A small (key, original index) record is made for every element.
 *  2. The records are sorted with a least-significant-digit radix sort, 11
 *     bits per pass. Only the bits in which the keys actually differ are
 *     sorted, so particle IDs take 3 passes rather than 6.
 *  3. The elements are gathered into their sorted order in a new vector,
 *     which then replaces the old one.
 *
 * Every step is split over the OpenMP threads in contiguous blocks. The sort
 * is stable, so the result is the same for any number of threads, also when
 * keys repeat. Needs room for a second copy of the vector plus 32 bytes per
 * element. Returns at once if the vector is already sorted. Runs on one
 * thread inside an active parallel region or without
 * OpenMP, and uses std::stable_sort for small vectors.
 *
 * GetKey(element) must return an integer type. If spare is given, its memory
 * is used for the sorted copy and it holds the unsorted elements (or is
 * untouched, if they were already sorted) on return; passing a vector that
 * is about to be discarded avoids mapping new memory, which is slow when
 * every MPI rank on a node does it at the same time. */
namespace ParallelSortDetail
{
struct Record_t
{
  std::uint64_t key; // key minus the smallest key
  std::uint64_t index;
};
const int DigitBits = 11;
const std::size_t NumDigits = (std::size_t)1 << DigitBits;
} // namespace ParallelSortDetail

template <class T, class KeyFn>
void ParallelSortByKey(std::vector<T> &elements, KeyFn GetKey, std::vector<T> *spare = nullptr)
{
  using namespace ParallelSortDetail;
  const std::size_t n = elements.size();

  const std::size_t MinRadixSize = 100000;
  if (n < MinRadixSize)
  {
    std::stable_sort(elements.begin(), elements.end(),
                     [&GetKey](const T &a, const T &b) { return GetKey(a) < GetKey(b); });
    return;
  }

  int nthreads = 1;
#ifdef _OPENMP
  if (!omp_in_parallel())
    nthreads = omp_get_max_threads();
#endif

  /* Thread t always handles elements [n t / nthreads, n (t + 1) / nthreads). */
  auto BlockBegin = [n, nthreads](int t) {
    return (n / nthreads) * t + std::min<std::size_t>(t, n % nthreads);
  };

  /* Smallest and largest key, and whether there is anything to do. */
  std::int64_t key_min = (std::int64_t)GetKey(elements[0]), key_max = key_min;
  std::size_t out_of_order = 0;
#pragma omp parallel for num_threads(nthreads) schedule(static) reduction(min : key_min) reduction(max : key_max) reduction(+ : out_of_order)
  for (std::size_t i = 0; i < n; i++)
  {
    const std::int64_t k = (std::int64_t)GetKey(elements[i]);
    key_min = std::min(key_min, k);
    key_max = std::max(key_max, k);
    if (i > 0 && k < (std::int64_t)GetKey(elements[i - 1]))
      out_of_order++;
  }
  if (out_of_order == 0)
    return;
  const std::uint64_t key_range = (std::uint64_t)key_max - (std::uint64_t)key_min;
  int num_passes = 0;
  while (num_passes * DigitBits < 64 && (key_range >> (num_passes * DigitBits)) != 0)
    num_passes++;

  /* 1. Records. new[] leaves them uninitialised, so memory is written once. */
  std::unique_ptr<Record_t[]> records(new Record_t[n]), scratch(new Record_t[n]);
#pragma omp parallel for num_threads(nthreads) schedule(static)
  for (std::size_t i = 0; i < n; i++)
  {
    records[i].key = (std::uint64_t)(std::int64_t)GetKey(elements[i]) - (std::uint64_t)key_min;
    records[i].index = i;
  }

  /* 2. Radix passes, from the least significant digit. cursor[t][d] is where
   * thread t writes its next record with digit d: after all records with a
   * smaller digit, and after those of earlier threads with the same digit.
   * That keeps the order of records with equal digits, which makes each pass,
   * and so the whole sort, stable. */
  std::vector<std::vector<std::size_t>> cursor(nthreads, std::vector<std::size_t>(NumDigits));
  Record_t *src = records.get(), *dst = scratch.get();
  for (int pass = 0; pass < num_passes; pass++)
  {
    const int shift = pass * DigitBits;
#pragma omp parallel num_threads(nthreads)
    {
      int t = 0;
#ifdef _OPENMP
      t = omp_get_thread_num();
#endif
      const std::size_t begin = BlockBegin(t), end = BlockBegin(t + 1);
      std::size_t *count = cursor[t].data();
      std::fill(count, count + NumDigits, 0);
      for (std::size_t i = begin; i < end; i++)
        count[(src[i].key >> shift) & (NumDigits - 1)]++;

#pragma omp barrier
#pragma omp single
      {
        std::size_t running = 0;
        for (std::size_t d = 0; d < NumDigits; d++)
          for (int u = 0; u < nthreads; u++)
          {
            const std::size_t c = cursor[u][d];
            cursor[u][d] = running;
            running += c;
          }
      }

      for (std::size_t i = begin; i < end; i++)
        dst[count[(src[i].key >> shift) & (NumDigits - 1)]++] = src[i];
    }
    std::swap(src, dst);
  }

  /* 3. Gather the elements in sorted order. The sorted copy goes into the
   * spare vector if the caller gave one, so that memory which is already
   * mapped is reused. Otherwise, a vector of a trivially constructible type
   * would be zeroed on one thread when created, so those go through a plain
   * buffer and are copied back. */
  if (spare != nullptr)
  {
    spare->resize(n);
    std::vector<T> &sorted = *spare;
#pragma omp parallel for num_threads(nthreads) schedule(static)
    for (std::size_t i = 0; i < n; i++)
      sorted[i] = elements[src[i].index];
    elements.swap(sorted);
  }
  else if (std::is_trivially_default_constructible<T>::value)
  {
    std::unique_ptr<T[]> sorted(new T[n]);
#pragma omp parallel for num_threads(nthreads) schedule(static)
    for (std::size_t i = 0; i < n; i++)
      sorted[i] = elements[src[i].index];
#pragma omp parallel for num_threads(nthreads) schedule(static)
    for (std::size_t i = 0; i < n; i++)
      elements[i] = sorted[i];
  }
  else
  {
    std::vector<T> sorted(n);
#pragma omp parallel for num_threads(nthreads) schedule(static)
    for (std::size_t i = 0; i < n; i++)
      sorted[i] = elements[src[i].index];
    elements.swap(sorted);
  }
}

#endif
