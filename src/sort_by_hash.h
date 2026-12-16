#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "datatypes.h"
#include "hash_integers.h"

/*
  Sort an array of particles by destination rank, where the destination MPI
  rank is determined by (HashInteger(p.Id) % comm_size). The input Particle_t type
  should have an Id field.

  Returns an array with the offset to the first particle to go to each rank.
*/
template <typename Particle_t>
std::vector<HBTInt> sort_by_hash(std::vector<Particle_t> &Particles, int comm_size)
{

  /* Each thread handles a contiguous block of particles. Counting per thread
   * and then placing each thread's particles after those of earlier threads
   * gives exactly the order of a serial pass: by destination rank, and in
   * input order within each rank. */
  const HBTInt N = Particles.size();
  int nthreads = 1;
#ifdef _OPENMP
  nthreads = omp_get_max_threads();
  if (N < 100000)
    nthreads = 1;
#endif
  std::vector<int> dest(N);
  std::vector<std::vector<HBTInt>> count(nthreads, std::vector<HBTInt>(comm_size, 0));
#pragma omp parallel num_threads(nthreads)
  {
    int t = 0;
#ifdef _OPENMP
    t = omp_get_thread_num();
#endif
    HBTInt begin = N * t / nthreads, end = N * (t + 1) / nthreads;
    for (HBTInt i = begin; i < end; i++)
    {
      dest[i] = RankFromIdHash(Particles[i].Id, comm_size);
      count[t][dest[i]] += 1;
    }
  }

  // Offset to the first particle for each rank, and for each thread within it
  std::vector<HBTInt> offset(comm_size, 0);
  std::vector<std::vector<HBTInt>> cursor(nthreads, std::vector<HBTInt>(comm_size, 0));
  HBTInt running = 0;
  for (int r = 0; r < comm_size; r++)
  {
    offset[r] = running;
    for (int t = 0; t < nthreads; t++)
    {
      cursor[t][r] = running;
      running += count[t][r];
    }
  }

  // Allocate storage for the sorted array and populate it
  std::vector<Particle_t> SortedParticles(N);
#pragma omp parallel num_threads(nthreads)
  {
    int t = 0;
#ifdef _OPENMP
    t = omp_get_thread_num();
#endif
    HBTInt begin = N * t / nthreads, end = N * (t + 1) / nthreads;
    auto &c = cursor[t];
    for (HBTInt i = begin; i < end; i++)
      SortedParticles[c[dest[i]]++] = Particles[i];
  }

  // Replace the original array
  Particles.swap(SortedParticles);

  return offset;
}
