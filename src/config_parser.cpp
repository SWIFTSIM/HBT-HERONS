#include <cstdlib>
#include <unordered_set>
#include "config_parser.h"

namespace PhysicalConst
{
  HBTReal G;
  HBTReal H0;
}

Parameter_t HBTConfig;

bool Parameter_t::TryCompulsoryParameterValue(std::string ParameterName, std::stringstream &ParameterValue)
{
#define TrySetPar(var, i)                                                                                              \
  if (ParameterName == #var)                                                                                           \
  {                                                                                                                    \
    ParameterValue >> var;                                                                                             \
    IsSet[i] = !ParameterValue.fail();                                                                                 \
    return true; /* Signals to not continue looking for matching parameter names */                                    \
  }

  TrySetPar(SnapshotPath, 0);
  TrySetPar(HaloPath, 1);
  TrySetPar(SubhaloPath, 2);
  TrySetPar(SnapshotFileBase, 3);
  TrySetPar(MaxSnapshotIndex, 4);
  TrySetPar(BoxSize, 5);
  TrySetPar(SofteningHalo, 6);

#undef TrySetPar

  return false; // This signals to continue looking for valid parameter names
}

bool Parameter_t::TrySingleValueParameter(std::string ParameterName, std::stringstream &ParameterValue)
{
#define TrySetPar(var)                                                                                                 \
  if (ParameterName == #var)                                                                                           \
  {                                                                                                                    \
    ParameterValue >> var;                                                                                             \
    return true; /* Signals to not continue looking for matching parameter names */                                    \
  }

  TrySetPar(SnapshotDirBase);
  TrySetPar(SnapshotFormat);
  TrySetPar(GroupFileFormat);
  TrySetPar(MaxConcurrentIO);
  TrySetPar(MinSnapshotIndex);
  TrySetPar(MinNumPartOfSub);
  TrySetPar(MinNumTracerPartOfSub);
  TrySetPar(NumTracerHostFinding);
  TrySetPar(NumTracersForDescendants);
  TrySetPar(ParticleIdNeedHash);
  TrySetPar(SnapshotIdUnsigned);
  TrySetPar(SaveBoundParticleProperties);
  TrySetPar(SaveBoundParticleBindingEnergies);
  TrySetPar(SaveBoundParticlePotentialEnergies);
  TrySetPar(MergeTrappedSubhalos);
  TrySetPar(BalanceOnUnbindingCost);
  TrySetPar(ThreadLargeGroups);
  TrySetPar(MergerCriterionSymmetric);
  TrySetPar(PotentialEstimateUpscaleMassesPerType);
  TrySetPar(MajorProgenitorMassRatio);
  TrySetPar(BoundMassPrecision);
  TrySetPar(SourceSubRelaxFactor);
  TrySetPar(SubCoreSizeFactor);
  TrySetPar(SubCoreSizeMin);
  TrySetPar(TreeAllocFactor);
  TrySetPar(TreeNodeOpenAngle);
  TrySetPar(TreeMinNumOfCells);
  TrySetPar(MaxSampleSizeOfPotentialEstimate);
  TrySetPar(RefineMostBoundParticle);
  TrySetPar(BoundFractionCenterRefinement);
  TrySetPar(MassInMsunh);
  TrySetPar(LengthInMpch);
  TrySetPar(VelInKmS);
  TrySetPar(PeriodicBoundaryOn);
  TrySetPar(SnapshotHasIdBlock);
  TrySetPar(MaxPhysicalSofteningHalo);
  TrySetPar(ParticlesSplit);
  TrySetPar(ReassignParticles);
  TrySetPar(NumNeighboursForReassignment);
#undef TrySetPar

  if (ParameterName == "GroupParticleIdMask")
  {
    ParameterValue >> std::hex >> GroupParticleIdMask >> std::dec;
    std::cout << "GroupParticleIdMask = " << std::hex << GroupParticleIdMask << std::dec << std::endl;
    return true;
  }

  return false; // This signals to continue looking for valid parameter names
}

bool Parameter_t::TryMultipleValueParameter(std::string ParameterName, std::stringstream &ParameterValues)
{

  if (ParameterName == "SnapshotIdList")
  {
    for (int i; ParameterValues >> i;)
      SnapshotIdList.push_back(i);
    return true;
  }
  if (ParameterName == "TracerParticleTypes")
  {
    /* Store as a vector first to output in Params.log in a human-readable
     * format */
    TracerParticleTypes.clear(); // To remove default values
    for (int i; ParameterValues >> i;)
      TracerParticleTypes.push_back(i);

    /* Create a bitmask, to be used internally by the code to identify valid
     * tracer particle types*/
    TracerParticleBitMask = 0;
    for (int i : TracerParticleTypes)
      TracerParticleBitMask += 1 << i;
    return true;
  }
  if (ParameterName == "DoNotSubsampleParticleTypes")
  {
    /* Store as a vector first to output in Params.log in a human-readable
     * format */
    DoNotSubsampleParticleTypes.clear(); // To remove default values
    for (int i; ParameterValues >> i;)
      DoNotSubsampleParticleTypes.push_back(i);

    /* Create a bitmask, to be used internally by the code to identify which
     * particles it should not subsample during unbinding. */
    DoNotSubsampleParticleBitMask = 0;

    /* We specified -1, we allow any particle type to be subsampled. */
    auto it = std::find(DoNotSubsampleParticleTypes.begin(), DoNotSubsampleParticleTypes.end(), -1);
    if (it != DoNotSubsampleParticleTypes.end())
    {
      /* Sanity check: we can only specify a single number if -1 is present. */
      if(DoNotSubsampleParticleTypes.size() > 1)
      {
        std::stringstream error_message;
        error_message << "DoNotSubsampleParticleTypes only takes a single number if -1 is present. " << std::endl;
        throw std::runtime_error(error_message.str());
      }

      /* Keep the bitmask as 0 so every particle type can be subsampled. */
      return true;
    }

    for (int i : DoNotSubsampleParticleTypes)
      DoNotSubsampleParticleBitMask += 1 << i;
    return true;
  }
  return false; // This signals to continue looking for valid parameter names
}

void Parameter_t::SetParameterValue(const std::string &line)
{
  /* Get the name of the parameter */
  std::stringstream ss(line);
  std::string name;
  ss >> name;

  /* We will try matching the name of the input parameter to those which have
   * been defined in the code. If we find a match, we assign its value. First
   * we try compulsory parameters, and then optional ones */
  std::stringstream error_message;
  if (TryCompulsoryParameterValue(name, ss) || TrySingleValueParameter(name, ss) || TryMultipleValueParameter(name, ss))
  {
    /* A read that stopped before the end of the line hit a value of the wrong
     * type, e.g. "abc" or "true" for a number. Reads that consumed everything
     * stop at the end of the line instead. */
    if (ss.fail() && !ss.eof())
    {
      error_message << "Could not read the value of configuration entry: " << line << std::endl;
      throw std::runtime_error(error_message.str());
    }

    /* Anything left over was not read, e.g. "e4" in "1e4" for an integer. */
    ss.clear();
    ss >> std::ws;
    if (!ss.eof())
    {
      error_message << "Unexpected extra text in configuration entry: " << line << std::endl;
      throw std::runtime_error(error_message.str());
    }
    return;
  }

  /* No matching parameter name has been found, throw an error message */
  error_message << "Unrecognized configuration entry: " << name << std::endl;
  throw std::runtime_error(error_message.str());
}

void Parameter_t::ParseConfigFile(const char *param_file)
{
  std::ifstream ifs;
  ifs.open(param_file);
  if (!ifs.is_open()) // or ifs.fail()
  {
    std::cerr << "Error: failed to open configuration: " << param_file << std::endl;
    exit(1);
  }
  std::vector<std::string> lines;
  std::string line;

  std::cout << "Reading configuration file " << param_file << std::endl;

  while (getline(ifs, line))
  {
    trim_trailing_garbage(line, "#[");
    trim_leading_garbage(line, " \t");
    if (!line.empty())
      SetParameterValue(line);
  }

  /* Default to MinNumTracerPartOfSub, using its value from the parameter file */
  if (NumTracerHostFinding == -1)
    NumTracerHostFinding = MinNumTracerPartOfSub;
  if (NumTracersForDescendants == -1)
    NumTracersForDescendants = MinNumTracerPartOfSub;

  CheckParameters();

  PhysicalConst::G = 43.0071 * (MassInMsunh / 1e10) / VelInKmS / VelInKmS / LengthInMpch;
  PhysicalConst::H0 = 100. * (1. / VelInKmS) / (1. / LengthInMpch);

  /* Particle splitting is only implemented for swift, where it is on by
   * default (only relevant for hydro runs). A value set in the parameter file
   * is kept. */
  if (SnapshotFormat != "swiftsim")
    ParticlesSplit = 0;
  else if (ParticlesSplit == -1)
    ParticlesSplit = 1;

  BoxHalf = BoxSize / 2.;
  TreeNodeResolution = SofteningHalo * 0.1;
  TreeNodeResolutionHalf = TreeNodeResolution / 2.;
  TreeNodeOpenAngleSquare = TreeNodeOpenAngle * TreeNodeOpenAngle;

  if (GroupFileFormat == "apostle_particle_index" || GroupFileFormat == "swiftsim_particle_index")
    GroupLoadedFullParticle = true;

  ReadSnapshotNameList();
}
void Parameter_t::ReadSnapshotNameList()
{ // to specify snapshotnamelist, create a file "snapshotlist.txt" under SubhaloPath, and list the filenames inside, one
  // per line.
  std::string snaplist_filename = SubhaloPath + "/snapshotlist.txt";
  std::ifstream ifs;
  ifs.open(snaplist_filename);
  if (ifs.is_open())
  {
    std::cout << "Found SnapshotNameList file " << snaplist_filename << std::endl;

    std::string line;
    while (getline(ifs, line))
    {
      trim_trailing_garbage(line, "#");
      std::istringstream ss(line);
      std::string name;
      ss >> name;
      if (!name.empty())
      {
        SnapshotNameList.push_back(name);
      }
    }
  }
  /* One name per snapshot index */
  if (SnapshotNameList.size() && (SnapshotNameList.size() != MaxSnapshotIndex + 1))
  {
    std::stringstream error_message;
    error_message << snaplist_filename << " has " << SnapshotNameList.size()
                  << " entries, but needs one per snapshot index (MaxSnapshotIndex + 1 = " << MaxSnapshotIndex + 1
                  << ")" << std::endl;
    throw std::runtime_error(error_message.str());
  }

  /* The readers look names up by SnapshotId, which only equals the snapshot
   * index without SnapshotIdList. */
  if (SnapshotNameList.size() && SnapshotIdList.size())
  {
    std::stringstream error_message;
    error_message << "Cannot use both SnapshotIdList and " << snaplist_filename << ". Remove one of them." << std::endl;
    throw std::runtime_error(error_message.str());
  }
}

/* Checks whether the all mandatory parameters have been specified */
void Parameter_t::CheckRequiredParameters()
{
  std::stringstream error_message; /* In case we need to raise an error. */

  if(!IsSet[0])
  {
    error_message << "SnapshotPath: Mandatory parameter not found." << std::endl;
    throw std::invalid_argument(error_message.str());
  }
  if(!IsSet[1])
  {
    error_message << "HaloPath: Mandatory parameter not found." << std::endl;
    throw std::invalid_argument(error_message.str());
  }
  if(!IsSet[2])
  {
    error_message << "SubhaloPath: Mandatory parameter not found." << std::endl;
    throw std::invalid_argument(error_message.str());
  }
  if(!IsSet[3])
  {
    error_message << "SnapshotFileBase: Mandatory parameter not found." << std::endl;
    throw std::invalid_argument(error_message.str());
  }
  if(!IsSet[4])
  {
    error_message << "MaxSnapshotIndex: Mandatory parameter not found." << std::endl;
    throw std::invalid_argument(error_message.str());
  }
  if(!IsSet[5])
  {
    error_message << "BoxSize: Mandatory parameter not found." << std::endl;
    throw std::invalid_argument(error_message.str());
  }
  if(!IsSet[6])
  {
    error_message << "SofteningHalo: Mandatory parameter not found." << std::endl;
    throw std::invalid_argument(error_message.str());
  }
}

/* Checks if we have duplicate values by creating a set, which will have the same
 * size as the input vector only if all its elements are unique. */
bool ContainsDuplicateValues(const std::vector<int> &InputVectorParameter)
{
  std::unordered_set<int> UniqueValues(InputVectorParameter.begin(), InputVectorParameter.end());
  return UniqueValues.size() != InputVectorParameter.size();
}

/* Checks whether the input parameters are valid */
void Parameter_t::CheckValidityParameters()
{
  std::stringstream error_message; /* In case we need to raise an error. */

  /* Unbinding stops once Nbound >= BoundMassPrecision * Nlast, which never
   * happens for values above 1. */
  if (BoundMassPrecision <= 0 || BoundMassPrecision > 1)
  {
    error_message << "BoundMassPrecision must be in (0, 1], got " << BoundMassPrecision << std::endl;
    throw std::invalid_argument(error_message.str());
  }

  /* Every resolved subhalo has at least MinNumTracerPartOfSub tracers. Using
   * more than that for host finding or descendants would mean using fewer
   * tracers, or non-tracer particles, for some subhaloes. */
  if ((NumTracerHostFinding < 1) || (NumTracerHostFinding > MinNumTracerPartOfSub))
  {
    error_message << "NumTracerHostFinding must be between 1 and MinNumTracerPartOfSub (" << MinNumTracerPartOfSub
                  << "), got " << NumTracerHostFinding << std::endl;
    throw std::invalid_argument(error_message.str());
  }
  if ((NumTracersForDescendants < 1) || (NumTracersForDescendants > MinNumTracerPartOfSub))
  {
    error_message << "NumTracersForDescendants must be between 1 and MinNumTracerPartOfSub (" << MinNumTracerPartOfSub
                  << "), got " << NumTracersForDescendants << std::endl;
    throw std::invalid_argument(error_message.str());
  }

  /* Make sure we have not provided duplicate entries for vector input types */
  {
    /* Every snapshot index up to MaxSnapshotIndex is looked up in SnapshotIdList. */
    if (SnapshotIdList.size() && (SnapshotIdList.size() < MaxSnapshotIndex + 1))
    {
      error_message << "SnapshotIdList has " << SnapshotIdList.size()
                    << " entries, but needs at least one per snapshot index (MaxSnapshotIndex + 1 = "
                    << MaxSnapshotIndex + 1 << ")" << std::endl;
      throw std::invalid_argument(error_message.str());
    }

    /* SnapshotIdList will be empty if no values are passed at runtime. */
    if(SnapshotIdList.size() && ContainsDuplicateValues(SnapshotIdList))
    {
      error_message << "SnapshotIdList: There are duplicate values, please remove repeated elements." << std::endl;
      throw std::invalid_argument(error_message.str());
    }

    /* Subhaloes need tracer particles to be resolved and to find their hosts */
    if(TracerParticleTypes.empty())
    {
      error_message << "TracerParticleTypes: At least one particle type must be given." << std::endl;
      throw std::invalid_argument(error_message.str());
    }

    for (int i : TracerParticleTypes)
      if ((i < 0) || (i >= TypeMax))
      {
        error_message << "TracerParticleTypes: " << i << " is not a valid particle type (0 to " << TypeMax - 1 << ")."
                      << std::endl;
        throw std::invalid_argument(error_message.str());
      }

    if(ContainsDuplicateValues(TracerParticleTypes))
    {
      error_message << "TracerParticleTypes: There are duplicate values, please remove repeated elements." << std::endl;
      throw std::invalid_argument(error_message.str());
    }

    if(ContainsDuplicateValues(DoNotSubsampleParticleTypes))
    {
      error_message << "DoNotSubsampleParticleTypes: There are duplicate values, please remove repeated elements." << std::endl;
      throw std::invalid_argument(error_message.str());
    }

    /* -1 (subsample every type) is also allowed, and was checked to be the only value when parsing */
    for (int i : DoNotSubsampleParticleTypes)
      if ((i != -1) && ((i < 0) || (i >= TypeMax)))
      {
        error_message << "DoNotSubsampleParticleTypes: " << i << " is not a valid particle type (0 to " << TypeMax - 1
                      << ", or -1)." << std::endl;
        throw std::invalid_argument(error_message.str());
      }
  }

  /* Checks relating to SnapshotIdList. */
  if (SnapshotIdList.size())
  {
    /* The snapshot ID list should be in ascending order. */
    if(!std::is_sorted(SnapshotIdList.begin(), SnapshotIdList.end()))
    {
      error_message << "SnapshotIdList: Values are not in ascending order." << std::endl;
      throw std::invalid_argument(error_message.str());
    }

    /* MaxSnapshotIndex should be consistent with SnapshotIdList */
    if (MaxSnapshotIndex != (SnapshotIdList.size() - 1))
    {
      error_message << "MaxSnapshotIndex (" << MaxSnapshotIndex << "): inconsistent with SnapshotIdList (SnapshotIdList.size() - 1 = " << (SnapshotIdList.size() - 1) << ")." << std::endl;
      throw std::invalid_argument(error_message.str());
    }
  }

  /* No negative values for MaxSampleSizeOfPotentialEstimate allowed. */
  if(MaxSampleSizeOfPotentialEstimate < 0)
  {
    error_message << "MaxSampleSizeOfPotentialEstimate: Negative values are not allowed. Use a value of 0 (no subsampling) or larger (subsampling)." << std::endl;
    throw std::invalid_argument(error_message.str());
  }

  /* We always need at least one particle for core properties of self-bound subhaloes. */
  if(SubCoreSizeMin < 1)
  {
    error_message << "SubCoreSizeMin: the minimum allowed value is 1. Increase the value of SubCoreSizeMin. " << std::endl;
    throw std::invalid_argument(error_message.str());
  }

  /* No negative values for SubCoreSizeFactor allowed and we cannot use more than
   * Nbound particles. */
  if((SubCoreSizeFactor < 0.) | (SubCoreSizeFactor > 1.))
  {
    error_message << "SubCoreSizeFactor: allowed values are only within [0, 1], with 0 disabling the core size scaling with Nbound." << std::endl;
    throw std::invalid_argument(error_message.str());
  }

  /* Cannot say we subsample in DMO and then disable DM particle subsampling.
   * Conversely, we cannot subsample in hydro and then disable subsampling for all
   * relevant particle types */
  {
#ifdef DM_ONLY
    std::vector<int> TestParticleTypes = {1};
#else
    std::vector<int> TestParticleTypes = {0, 1, 4, 5};
#endif

    /* Create a bit mask corresponding to disabling subsampling for all relevant types */
    int TestBitMask = 0;
    for (int i : TestParticleTypes)
      TestBitMask += 1 << i;

    /* Does the mask generated from the user input disable subsampling for all
     * of these types (and possibly others), while subsampling is enabled? */
    if ((MaxSampleSizeOfPotentialEstimate > 0) && ((DoNotSubsampleParticleBitMask & TestBitMask) == TestBitMask))
    {
#ifdef DM_ONLY
      error_message << "Cannot enable subsampling (MaxSampleSizeOfPotentialEstimate > 0) and then disable subsampling (DoNotSubsampleParticleTypes 1) in DMO simulations. Disable either of the two options." << std::endl;
#else
      error_message << "Cannot enable subsampling (MaxSampleSizeOfPotentialEstimate > 0) and then disable subsampling (DoNotSubsampleParticleTypes 0 1 4 5) in HYDRO simulations. Disable either of the two options." << std::endl;
#endif
      throw std::invalid_argument(error_message.str());
    }
  }
}

/* Checks if the input parameter file contains all required parameters and that
 * they have valid values. */
void Parameter_t::CheckParameters()
{
  CheckRequiredParameters();
  CheckValidityParameters();
}

void ParseHBTParams(int argc, char **argv, Parameter_t &config, int &snapshot_start, int &snapshot_end)
{
  if (argc < 2)
  {
    std::cerr << "Usage: " << argv[0] << " [parameter_file] <SnapshotIndex_start> <SnapshotIndex_end>" << std::endl;
    exit(1);
  }
  config.ParseConfigFile(argv[1]);
  if (argc == 2)
  {
    snapshot_start = config.MinSnapshotIndex;
    snapshot_end = config.MaxSnapshotIndex;
  }
  else
  {
    snapshot_start = atoi(argv[2]);
    if (argc > 3)
      snapshot_end = atoi(argv[3]);
    else
      snapshot_end = snapshot_start;
  }
  std::cout << "Running " << argv[0] << " from SnapshotIndex (SnapshotId) " << snapshot_start \
            << " (" << (HBTConfig.SnapshotIdList.size() ? HBTConfig.SnapshotIdList[snapshot_start] : snapshot_start) \
            << ") to " << snapshot_end <<  " (" << (HBTConfig.SnapshotIdList.size() ? HBTConfig.SnapshotIdList[snapshot_end] : snapshot_end) \
            << ") using configuration file " << argv[1] << std::endl;
}

void Parameter_t::BroadCast(MpiWorker_t &world, int root)
/*sync parameters and physical consts across*/
{
#define _SyncVec(x, t) world.SyncContainer(x, t, root)
#define _SyncAtom(x, t) world.SyncAtom(x, t, root)
#define _SyncBool(x) world.SyncAtomBool(x, root)
#define _SyncVecBool(x) world.SyncVectorBool(x, root)
#define _SyncReal(x) _SyncAtom(x, MPI_HBT_REAL)

  _SyncVec(SnapshotPath, MPI_CHAR);
  _SyncVec(HaloPath, MPI_CHAR);
  _SyncVec(SubhaloPath, MPI_CHAR);
  _SyncVec(SnapshotFileBase, MPI_CHAR);
  _SyncAtom(MaxSnapshotIndex, MPI_INT);
  _SyncReal(BoxSize);
  _SyncReal(SofteningHalo);
  _SyncReal(MaxPhysicalSofteningHalo);
  _SyncVecBool(IsSet);

  _SyncVec(SnapshotDirBase, MPI_CHAR);
  _SyncVec(SnapshotFormat, MPI_CHAR);
  _SyncVec(GroupFileFormat, MPI_CHAR);
  _SyncAtom(MaxConcurrentIO, MPI_INT);
  _SyncAtom(MinSnapshotIndex, MPI_INT);
  _SyncAtom(MinNumPartOfSub, MPI_INT);
  _SyncAtom(MinNumTracerPartOfSub, MPI_INT);
  _SyncAtom(NumTracerHostFinding, MPI_INT);
  _SyncAtom(NumTracersForDescendants, MPI_INT);
  _SyncAtom(GroupParticleIdMask, MPI_LONG);
  _SyncReal(MassInMsunh);
  _SyncReal(LengthInMpch);
  _SyncReal(VelInKmS);
  _SyncBool(PeriodicBoundaryOn);
  _SyncBool(SnapshotHasIdBlock);
  _SyncBool(ParticleIdNeedHash);
  _SyncBool(SnapshotIdUnsigned);
  _SyncBool(SaveBoundParticleProperties);
  _SyncBool(SaveBoundParticleBindingEnergies);
  _SyncBool(SaveBoundParticlePotentialEnergies);
  _SyncBool(MergeTrappedSubhalos);
  _SyncBool(BalanceOnUnbindingCost);
  _SyncBool(ThreadLargeGroups);
  _SyncBool(MergerCriterionSymmetric);
  _SyncBool(PotentialEstimateUpscaleMassesPerType);
  _SyncVec(SnapshotIdList, MPI_INT);
  world.SyncVectorString(SnapshotNameList, root);

  _SyncReal(MajorProgenitorMassRatio);
#ifdef ALLOW_BINARY_SYSTEM
  _SyncReal(BinaryMassRatioLimit);
#endif
  _SyncReal(BoundMassPrecision);
  _SyncReal(SourceSubRelaxFactor);
  _SyncReal(SubCoreSizeFactor);
  _SyncAtom(SubCoreSizeMin, MPI_HBT_INT);

  _SyncReal(TreeAllocFactor);
  _SyncReal(TreeNodeOpenAngle);
  _SyncAtom(TreeMinNumOfCells, MPI_HBT_INT);

  _SyncAtom(MaxSampleSizeOfPotentialEstimate, MPI_HBT_INT);
  _SyncBool(RefineMostBoundParticle);
  _SyncReal(BoundFractionCenterRefinement);

  _SyncReal(TreeNodeOpenAngleSquare);
  _SyncReal(TreeNodeResolution);
  _SyncReal(TreeNodeResolutionHalf);
  _SyncReal(BoxHalf);

  _SyncAtom(ParticleNullGroupId,
            MPI_HBT_INT); // Sync here for consistency, but uninitialised until read from snapshots.

  _SyncBool(GroupLoadedFullParticle);
  _SyncAtom(TracerParticleBitMask, MPI_INT);
  _SyncAtom(DoNotSubsampleParticleBitMask, MPI_INT);
  _SyncAtom(ParticlesSplit, MPI_INT);
  _SyncAtom(ReassignParticles, MPI_INT);
  _SyncAtom(NumNeighboursForReassignment, MPI_INT);
  //---------------end sync params-------------------------//

  _SyncReal(PhysicalConst::G);
  _SyncReal(PhysicalConst::H0);

#undef _SyncVec
#undef _SyncAtom
#undef _SyncBool
#undef _SyncVecBool
#undef _SyncReal
}
void Parameter_t::DumpParameters()
{
#ifndef HBT_VERSION
  std::cout << "Warning: HBT_VERSION unknown.\n";
#define HBT_VERSION "unknown"
#endif
  std::string filename = SubhaloPath + "/Parameters.log";
  std::ofstream version_file(filename, std::ios::out | std::ios::trunc);
  if (!version_file.is_open())
  {
    std::cerr << "Error opening " << filename << " for parameter dump." << std::endl;
    exit(1);
  }
  version_file << "#VERSION " << HBT_VERSION << std::endl;

#define DumpPar(var) version_file << #var << " " << var << std::endl;
#define DumpComment(var)                                                                                               \
  {                                                                                                                    \
    version_file << "#";                                                                                               \
    DumpPar(var);                                                                                                      \
  }
#define DumpHeader(title)                                                                                              \
  {                                                                                                                    \
    version_file << std::endl;                                                                                              \
    version_file << "[" << title << "]" << std::endl;                                                                       \
  }

  DumpHeader("File paths");
  DumpPar(SnapshotPath);
  DumpPar(HaloPath);
  DumpPar(SubhaloPath);
  DumpPar(SnapshotFileBase);
  DumpPar(SnapshotDirBase);

  DumpHeader("File IO");
  DumpPar(SnapshotFormat);
  DumpPar(GroupFileFormat);
  DumpPar(MaxConcurrentIO);
  DumpPar(MinSnapshotIndex);
  DumpPar(MaxSnapshotIndex);
  if (SnapshotIdList.size())
  {
    version_file << "SnapshotIdList";
    for (auto &&i : SnapshotIdList)
      version_file << " " << i;
    version_file << std::endl;
  }

  if (SnapshotNameList.size())
  {
    version_file << "#SnapshotNameList";
    for (auto &&i : SnapshotNameList)
      version_file << " " << i;
    version_file << std::endl;
  }

  DumpHeader("Particle Properties");
  DumpComment(GroupLoadedFullParticle);
  DumpPar(SnapshotHasIdBlock);
  DumpPar(ParticleIdNeedHash);
  DumpPar(SnapshotIdUnsigned);
  DumpPar(SaveBoundParticleProperties);
  DumpPar(SaveBoundParticleBindingEnergies);
  DumpPar(SaveBoundParticlePotentialEnergies);
#ifndef DM_ONLY
  DumpPar(ParticlesSplit);
#endif
  if (GroupParticleIdMask)
    version_file << "GroupParticleIdMask " << std::hex << GroupParticleIdMask << std::dec << std::endl;

  DumpHeader("Units");
  DumpPar(MassInMsunh);
  DumpPar(LengthInMpch);
  DumpPar(VelInKmS);

  DumpHeader("Gravity tree");
  DumpPar(TreeAllocFactor);
  DumpPar(TreeNodeOpenAngle);
  DumpPar(TreeMinNumOfCells);

  DumpHeader("Gravity softening");
  DumpPar(SofteningHalo);
  DumpPar(MaxPhysicalSofteningHalo);

  DumpHeader("Simulation Box");
  DumpPar(BoxSize);
  DumpPar(PeriodicBoundaryOn);

  DumpHeader("Subhalo Unbinding");
  DumpPar(SubCoreSizeMin);
  DumpPar(SubCoreSizeFactor);
  DumpPar(BoundMassPrecision);
  DumpPar(SourceSubRelaxFactor);
  DumpPar(RefineMostBoundParticle);
  if (RefineMostBoundParticle)
    DumpPar(BoundFractionCenterRefinement);
  DumpPar(MaxSampleSizeOfPotentialEstimate);
  DumpPar(PotentialEstimateUpscaleMassesPerType);
  if (DoNotSubsampleParticleTypes.size())
  {
    version_file << "DoNotSubsampleParticleTypes";
    for (auto &&i : DoNotSubsampleParticleTypes)
      version_file << " " << i;
    version_file << std::endl;
  }

  DumpHeader("Subhalo Tracking");
  DumpPar(MinNumPartOfSub);
  DumpPar(MinNumTracerPartOfSub);
  DumpPar(NumTracerHostFinding);
  DumpPar(NumTracersForDescendants);
  if (TracerParticleTypes.size())
  {
    version_file << "TracerParticleTypes";
    for (auto &&i : TracerParticleTypes)
      version_file << " " << i;
    version_file << std::endl;
  }
  DumpPar(MergeTrappedSubhalos);
  DumpPar(BalanceOnUnbindingCost);
  DumpPar(ThreadLargeGroups);
  DumpPar(MergerCriterionSymmetric);
  DumpPar(MajorProgenitorMassRatio);
  DumpPar(ReassignParticles);
  DumpPar(NumNeighboursForReassignment);

#undef DumpPar
#undef DumpHeader
#undef DumpComment
  version_file.close();
}

HBTReal Parameter_t::GetCurrentSoftening(HBTReal ScaleFactor)
{
  // Only one softening defined, use comoving
  if (MaxPhysicalSofteningHalo == -1)
    return SofteningHalo;

  // If two are defined, choose the one with the smallest value
  return std::min(SofteningHalo, MaxPhysicalSofteningHalo / ScaleFactor);
}
