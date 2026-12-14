#ifndef MYMATH_HEADER_INCLUDED
#define MYMATH_HEADER_INCLUDED

#include <iostream>
#include <iterator>
#include <fstream>
#include <iomanip>
#include <algorithm>
#include <assert.h>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <mpi.h>
#include <sys/stat.h>
#include <vector>

#include "datatypes.h"

#define VecDot(x, y) ((x)[0] * (y)[0] + (x)[1] * (y)[1] + (x)[2] * (y)[2])
#define VecNorm(x) VecDot(x, x)

extern int GetGrid(HBTReal x, HBTReal step, int dim);
extern int AssignCell(const HBTxyz &Pos, const HBTxyz &step, const std::vector<int> &dims);

template <class T>
void VectorFree(std::vector<T> &x)
{
  std::vector<T>().swap(x);
}

template <class T, class T2>
size_t CompileOffsets(const std::vector<T> &Counts, std::vector<T2> &Offsets)
{
  size_t offset = 0;
  Offsets.resize(Counts.size());
  for (size_t i = 0; i < Counts.size(); i++)
  {
    Offsets[i] = offset;
    offset += Counts[i];
  }
  return offset;
}

template <class CountIterator_t, class OffsetIterator_t>
size_t CompileOffsets(CountIterator_t CountBegin, CountIterator_t CountEnd, OffsetIterator_t OffsetBegin)
{
  size_t offset = 0;
  auto it_off = OffsetBegin;
  for (auto it = CountBegin; it != CountEnd; ++it)
  {
    *it_off++ = offset;
    offset += *it;
  }
  return offset;
}

template <class T, class UnaryPredicate>
inline void RemoveFromVector(std::vector<T> &v, UnaryPredicate p)
{
  v.erase(remove_if(v.begin(), v.end(), p), v.end());
}

/* Will be used to measure internal timings against the time at which the current
 * snapshot begun being analysed. */
inline std::chrono::high_resolution_clock::time_point &ReferenceTime() {
  static std::chrono::high_resolution_clock::time_point ReferenceTime;
  return ReferenceTime;
}

class Timer_t
{
private:
  int FixTickNum(int itick)
  {
    return itick < 0 ? itick + Size() : itick;
  }
public:
  std::vector<std::chrono::high_resolution_clock::time_point> tickers;
  std::vector<std::string> names;
  Timer_t() {tickers.reserve(20);}

  /* Every rank store the time without waiting for other ranks to finish. */
  void Tick(std::string name)
  {
    tickers.push_back(std::chrono::high_resolution_clock::now());
    names.push_back(name);
  }

  /* We only store the time once all ranks reach the barrier, i.e. synchronised
   * ticking. */
  void Tick(std::string name, MPI_Comm comm)
  {
    MPI_Barrier(comm);
    Tick(name);
  }

  /* Clear all time information */
  void Reset()
  {
    tickers.clear();
    names.clear();
  }

  /* Number of entries in the ticker vector. */
  size_t Size()
  {
    return tickers.size();
  }

  /* Returns the seconds spent from two consecutive tick entries. If unspecified,
   * it returns the interval between the last two ticks. */
  double GetSeconds(int itick = -1)
  {
    itick = FixTickNum(itick);
    return GetSeconds(itick, itick - 1);
  }

  /* Returns the seconds spent from two arbitrary timer entries. */
  double GetSeconds(int itick, int itick0)
  {
    itick = FixTickNum(itick);
    itick0 = FixTickNum(itick0);
    if (itick < itick0)
      std::swap(itick, itick0);

    return std::chrono::duration_cast<std::chrono::duration<double>>(tickers[itick] - tickers[itick0]).count();
  }

  double SaveSnapshotTiming(const std::string SubhaloPath, const int SnapshotIndex, const int SnapshotId)
  {
    /* Create or open the timing log file */
    std::ofstream TimeLog;
    TimeLog.open(SubhaloPath + "/timing.log", std::fstream::out | std::fstream::app);
    TimeLog << std::fixed << std::setprecision(3);

    /* To report on how long the snapshot took to analyse in total. Only rank 0
     * will print, so no need to synchronise. */
    double TotalTime = 0;

    /* Append line */
    TimeLog << SnapshotIndex << " \t" << SnapshotId;
    for (int i = 1; i < Size(); i++)
    {
      TimeLog << "\t" << names[i] << "=" << GetSeconds(i);
      TotalTime += GetSeconds(i);
    }
    TimeLog << std::endl;
    TimeLog.close();

    return TotalTime;
  }
};

extern Timer_t global_timer;

/* Self-calibrating model of how long it takes to unbind a FoF group as a
 * function of its particle number. The time per particle is measured during
 * the unbinding of every snapshot, in logarithmic bins of group size, and is
 * used to weight FoF groups when distributing them across ranks in the next
 * snapshot. Before the first measurement every particle costs the same, which
 * reduces to balancing particle counts. */
class UnbindingCostModel_t
{
public:
  static const int NumBins = 36; // 4 bins per decade, up to 1e9 particles
  std::vector<double> SecondsPerParticle;
  bool IsCalibrated;
  UnbindingCostModel_t() : SecondsPerParticle(NumBins, 0.), IsCalibrated(false) {}

  static int Bin(HBTInt NumberParticles)
  {
    if (NumberParticles < 1)
      return 0;
    int bin = (int)(4. * std::log10((double)NumberParticles));
    return std::min(bin, NumBins - 1);
  }

  /* Combines the measurements of all ranks and replaces the model. LocalTime
   * and LocalParticles hold the summed unbinding time and particle number of
   * the local FoF groups in each bin. */
  void Calibrate(MPI_Comm comm, std::vector<double> LocalTime, std::vector<double> LocalParticles)
  {
    MPI_Allreduce(MPI_IN_PLACE, LocalTime.data(), NumBins, MPI_DOUBLE, MPI_SUM, comm);
    MPI_Allreduce(MPI_IN_PLACE, LocalParticles.data(), NumBins, MPI_DOUBLE, MPI_SUM, comm);

    bool AnyData = false;
    for (int i = 0; i < NumBins; i++)
    {
      SecondsPerParticle[i] = (LocalParticles[i] > 0) ? LocalTime[i] / LocalParticles[i] : 0.;
      AnyData |= SecondsPerParticle[i] > 0;
    }
    if (!AnyData)
    {
      IsCalibrated = false;
      return;
    }

    /* Empty bins take the value of the nearest populated bin below them (or
     * above, for the leading ones). */
    for (int i = 1; i < NumBins; i++)
      if (SecondsPerParticle[i] <= 0)
        SecondsPerParticle[i] = SecondsPerParticle[i - 1];
    for (int i = NumBins - 2; i >= 0; i--)
      if (SecondsPerParticle[i] <= 0)
        SecondsPerParticle[i] = SecondsPerParticle[i + 1];
    IsCalibrated = true;
  }

  /* Predicted cost of a FoF group, in integer nanoseconds if calibrated and in
   * particles otherwise. */
  HBTInt Weight(HBTInt NumberParticles) const
  {
    if (!IsCalibrated)
      return NumberParticles;
    return (HBTInt)(1e9 * SecondsPerParticle[Bin(NumberParticles)] * NumberParticles) + 1;
  }
};

extern UnbindingCostModel_t UnbindingCostModel;

#define myfopen(filepointer, filename, filemode)                                                                       \
  if (!((filepointer) = fopen(filename, filemode)))                                                                    \
  {                                                                                                                    \
    fprintf(stderr, "Error opening file %s\n", filename);                                                              \
    fflush(stderr);                                                                                                    \
    exit(1);                                                                                                           \
  }

#define get_bit(x, k) (((x) & (1 << k)) >> k)
extern int count_pattern_files(char *filename_pattern);
extern void swap_Nbyte(void *data2swap, size_t nel, size_t mbyte);
extern size_t SkipFortranBlock(FILE *fp, bool NeedByteSwap);

template <class T, std::size_t N>
std::ostream &operator<<(std::ostream &o, const std::array<T, N> &arr)
{
  o << "(";
  copy(arr.cbegin(), arr.cend(), std::ostream_iterator<T>(o, ", "));
  o << ")";
  return o;
}

template <class T>
std::ostream &operator<<(std::ostream &o, const std::vector<T> &vec)
{
  o << "(";
  copy(vec.cbegin(), vec.cend(), std::ostream_iterator<T>(o, ", "));
  o << ")";
  return o;
}

inline size_t fread_swap(void *buf, const size_t member_size, const size_t member_count, FILE *fp,
                         const bool FlagByteSwap)
{
  size_t Nread;
  Nread = std::fread(buf, member_size, member_count, fp);
  if (FlagByteSwap)
    swap_Nbyte(buf, member_count, member_size);
  return Nread;
}
inline bool file_exist(char *filename)
{
  struct stat buffer;
  return (stat(filename, &buffer) == 0);
}
inline long int BytesToEOF(FILE *fp)
{
  fpos_t fpos;
  fgetpos(fp, &fpos);

  long int offset = ftell(fp);
  fseek(fp, 0L, SEEK_END);
  long int offset_end = ftell(fp);

  fsetpos(fp, &fpos);

  return (offset_end - offset);
}
inline HBTReal position_modulus(HBTReal x, HBTReal boxsize)
{ // shift the positions to within [0,boxsize)
  HBTReal y;
  if (x >= 0 && x < boxsize)
    return x;
  y = x / boxsize;
  return (y - floor(y)) * boxsize;
}
inline HBTReal Distance2(const HBTReal x[3], const HBTReal y[3])
{
  HBTxyz dx;
  dx[0] = x[0] - y[0];
  dx[1] = x[1] - y[1];
  dx[2] = x[2] - y[2];
  return dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];
}
inline HBTReal Distance(const HBTReal x[3], const HBTReal y[3])
{
  return sqrt(Distance2(x, y));
}
inline HBTReal Distance(const HBTxyz &x, const HBTxyz &y)
{
  return Distance(x.data(), y.data());
}
inline HBTReal Distance(const HBTxyz &x, const HBTReal y[3])
{
  return Distance(x.data(), y);
}
inline HBTReal Distance(const HBTReal x[3], const HBTxyz &y)
{
  return Distance(x, y.data());
}

template <class T>
class FortranBlock
{
  std::vector<T> Data;
  typedef T Txyz[3];

public:
  FortranBlock() : Data()
  {
  }
  FortranBlock(FILE *fp, const size_t n_read, const size_t n_skip, bool NeedByteSwap = false) : Data(n_read)
  {
    Read(fp, n_read, n_skip, NeedByteSwap);
  }
  void Read(FILE *fp, const size_t n_read, const size_t n_skip, bool NeedByteSwap = false)
  /*read n_read members from the current block of fp.
   * skip n_skip elements before reading.
   * T specify the input datatype. if T and U has the same size, read directly into outbuffer; otherwise the elements
   * are converted from type U to type T in a temporary buffer and then copied to outbuffer.
   */
  {
#define myfread(buf, size, count, fp) fread_swap(buf, size, count, fp, NeedByteSwap)
#define ReadBlockSize(a) myfread(&a, sizeof(a), 1, fp)
    int blocksize, blocksize2;
    ReadBlockSize(blocksize);
    size_t block_member_size = sizeof(T);
    Data.resize(n_read);
    fseek(fp, n_skip * block_member_size, SEEK_CUR);
    myfread(Data.data(), block_member_size, n_read, fp);
    fseek(fp, blocksize - (n_skip + n_read) * block_member_size, SEEK_CUR);
    ReadBlockSize(blocksize2);
    assert(blocksize == blocksize2);
#undef ReadBlockSize
#undef myfread
  }
  const T *data()
  {
    return Data.data();
  }
  const T &operator[](const size_t index)
  {
    return Data[index];
  }
  HBTInt size() const
  {
    return Data.size();
  }
  T *begin()
  {
    return Data.data();
  }
  T *end()
  {
    return Data.data() + Data.size();
  }
  Txyz *data_reshape()
  {
    return (Txyz *)Data.data();
  }
};

extern std::vector<int> ClosestFactors(int N, int dim);
extern void AssignTasks(HBTInt worker_id, HBTInt nworkers, HBTInt ntasks, HBTInt &task_begin, HBTInt &task_end);

#endif // of MYMATH_HEADER_INCLUDED
