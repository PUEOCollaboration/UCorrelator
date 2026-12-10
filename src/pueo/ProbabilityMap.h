#ifndef PUEO_UCORRELATOR_PROBABILITY_MAP
#define PUEO_UCORRELATOR_PROBABILITY_MAP

/** Probability Map Clustering implementation
 * 
 * For each AntarcticSegment, defined by the AntarcticSegmentationScheme,  we store: 
 *
 *
 *
 * Cosmin Deaconu <cozzyd@kicp.uchicago.edu>
 *
 */ 

#include <math.h> 
#include "AntarcticaGeometry.h" 
#include "pueo/EventSummary.h" 
#include "RefractionModel.h" 
#include "pueo/PointingResolutionModel.h" 
#include <vector> 
#include "TBits.h" 
#include "TMutex.h"

class TFile; 
namespace  pueo 
{
namespace nav { class Attitude; }
namespace UCorrelator
{

const double defaultLevelThresholds[] = {1,2,3,4,5,6,7,8,9,10}; //these are give in in mahalanobis distance 
const AntarcticSegmentationScheme &  defaultSegmentationScheme(); 
const UCorrelator::PointingResolutionModel & defaultPointingResolutionModel(); 

class ProbabilityMap   : public TObject 
{
public: 

  /** Conversions between integrated probability and mahalanobis_distance */
  static double cdf2dist(double p) { return sqrt(-2 * log1p(-p)); }
  static double dist2cdf(double d) { return -expm1(-d*d/2.);      }  

  static double get_two_pi_sqrt_det(double sigma1, double sigma2, double corr) { return  2*M_PI * sigma1 * sigma2 * sqrt(1.-corr*corr); }
  static double get_inv_two_pi_sqrt_det(double sigma1, double sigma2, double corr) { return pow ( get_two_pi_sqrt_det(sigma1,sigma2,corr),  double(-1)); }

  /** Conversion between probability density and mahalanobis  distance */ 
  static double dist2dens(double dist, double inv_two_pi_sqrt_det)  { return inv_two_pi_sqrt_det * exp(-dist*dist/2.); }
  static double dens2dist(double dens, double two_pi_sqrt_det)  {  return  sqrt(-2*log (two_pi_sqrt_det * dens )); }  


  /** this encodes configuration for the ProbabilityMap */ 
  struct Params
  {

    Params() 
      : seg(&defaultSegmentationScheme()), 
      point(&defaultPointingResolutionModel()), 
      level_thresholds(defaultLevelThresholds, defaultLevelThresholds + sizeof(defaultLevelThresholds) / sizeof(*defaultLevelThresholds)), 
      dataset(RampdemReader::rampdem), 
      refract(0), 
      maximum_distance(20),
      min_p_on_continent (1e-3) , 
      projection(BACKWARD), 
      collision_detection(true) , 
      max_dphi(5), 
      max_dtheta(5),
      verbosity(0) 
    {

    }

    const AntarcticSegmentationScheme * seg; 
    const PointingResolutionModel * point;  
    std::vector<double> level_thresholds; 
    RampdemReader::dataSet dataset; 
    const Refraction::Model * refract; 
    double maximum_distance; 
    double min_p_on_continent; 

    enum ProjectionMode
    {
      MC, 
      BACKWARD
    } projection; 

    bool collision_detection; 

    struct CollisionDetectionParams
    {
      CollisionDetectionParams() 
      {
        dx = 1000; 
        grace = 0;
      } 
      double dx; 
      double grace; 
    } collision_params;

    struct MCParams
    {
      MCParams() 
      {
        n = 100e6; 
      }
      long long n;

    } mc_params; 

    struct BackwardParams
    {
      BackwardParams() 
      {
        num_samples_per_bin = 9; // initial number of samples to grab from a map segment, should be a perfect square
        enhance_threshold = 0.01; //threshold to enhance if any delauanay region has an area greater than this 
        max_enhance_levels = 4; // determines the length of the array that stores num_samples_per_bin in increasing order
        el_cutoff = 0; 
        random_sampling_enabled = false; 
      }

      int num_samples_per_bin; 
      double el_cutoff; 
      double enhance_threshold;
      int max_enhance_levels; 
      bool random_sampling_enabled;
    } backwards_params; 

    double max_dphi; 
    double max_dtheta; 
    int verbosity; 

    ClassDef(Params,6); 
    virtual ~Params() { ; }  
  }; 


  /** Initialize a probability map. If you pass 0 for params, the defaults are used; */
  ProbabilityMap( const Params  * p  = 0 );




  virtual ~ProbabilityMap() { ; } 

  /** Used to combine information from various maps */ 
  int combineWith(const ProbabilityMap & other); 

  /** Add a point to the clustering. Returns the number of segments that had a non-zero contributions */ 
  int add(const EventSummary * sum , const nav::Attitude * pat, pol::pol_t pol, int peak = 0, double weight = 1, TFile * debugfile = 0); 



  /** This method actually does most of the hard work. 
   *  
   *
   * Some day I'll document it. 
   *
   *  
   *
   */
  double computeContributions(const EventSummary * sum, const nav::Attitude * pat, 
                              pol::pol_t pol, int peak, 
                              std::vector<std::pair<int,double> > & contribution, 
                              std::vector<std::pair<int,double> > * base_contributions = 0,
                              std::vector<std::pair<int,double> > * occlusion = 0, 
                              std::vector<std::pair<int,double> > * maximum_density = 0, 
                              TFile * debugfile = 0) const; 



  enum OverlapMode
  {
    OVERLAP_SUM_SQRTS,  //use sum of sqrts  
    OVERLAP_SQRT_SUMS,  //use sqrt of sums
    OVERLAP_SUMS,       //use sums (doesn't really make sense) 
    OVERLAP_MAXES       //use maxes (emulating the old clustering style) 
  }; 

  /** @brief Check the overlap of a point (ie event) with the probability map.
   *  Think quantum mechanics, or see [overlap integral](https://en.wikipedia.org/wiki/Orbital_overlap)
   *  This is why it makes sense that we're using sqare roots of the probabilities (amplitudes in QM).
   *
   *  @note If the point is already in the probability map,
   *  remove_self_contribution should be true so that it won't count against itself.
   *  If you are checking a point not in the map already with the map, you should set it to false. 
   */ 
  double overlap(const EventSummary * sum , const nav::Attitude * pat, 
                 pol::pol_t pol, int peak = 0, bool normalized = false, 
                 double weight = 1, 
                 std::vector<std::pair<int,double> >  * bases = 0,
                 OverlapMode mode = OVERLAP_SUM_SQRTS, 
                 bool remove_self_contribution =true,
                 std::vector<std::pair<int,double> > * segments = 0, //way 
                 std::vector<std::pair<int,double> > * max_dens = 0,  //too 
                 double * inv_two_pi_sqrt_det = 0 //much
                 ) const ;   //auxiliary stuff 

  /* These are probability sums */ 
  double getProbSumsIntegral(bool normalizd = false) const; 
  const double* getProbSums(bool normalized = false) const { return normalized ? &ps_norm[0] : &ps[0]; } 
  const double* getProbSumsWithoutBases(int base_level, bool normalized = false) const { return normalized ? &ps_norm_without_base[base_level][0] : &ps_without_base[base_level][0]; } 
  const double* getProbSqrtSums(bool normalized = false) const { return normalized ? &sqrt_ps_norm[0] : &sqrt_ps[0]; } 
  const double* getProbSqrtSumsWithoutBases(int base_level, bool normalized = false) const { return normalized ? &sqrt_ps_norm_without_base[base_level][0] : &sqrt_ps_without_base[base_level][0]; } 
  const double* getProbMaxes(bool normalized = false) const { return normalized ? &max1_ps_norm[0] : & max1_ps[0]; } 
  const double* getProbSecondMaxes(bool normalized = false) const { return normalized ? &max2_ps_norm[0] : & max2_ps[0]; } 
  const double* getOccludedFractionSum() const { return &fraction_occluded[0]; } 

  const int* getNAboveLevel(int level, bool normalized = false) const { return normalized ? &n_above_level_norm[level][0] : &n_above_level[level][0]; } 
  const int* getNAboveLevelWithoutBases(int level, bool normalized = false) const { return normalized ? &n_above_level_without_base_norm[level][0] : &n_above_level_without_base[level][0]; } 

  const double* getWgtAboveLevel(int level, bool normalized=false) const
  { return normalized ? &wgt_above_level_norm[level][0] : & wgt_above_level[level][0]; } 
  const double* getWgtAboveLevelWithoutBases(int level, bool normalized=false) const 
  { return normalized ? &wgt_above_level_without_base_norm[level][0] : &wgt_above_level_without_base[level][0]; } 

  size_t NLevels() const { return p.level_thresholds.size(); } 
  double getLevel(int level) const { return p.level_thresholds[level]; } 

  const AntarcticSegmentationScheme * segmentationScheme() const { return p.seg; } 
  double maxDistance() const { return p.maximum_distance; } 

  /** Return the number of bases considered ...  this should match BaseList::getBases() + BaseList::getPaths(
   *  for the right ANITA version
   *
   * The bases are indexed with stationary bases first followed by paths. */ 
  size_t getNBases() const { return base_sums.size(); } 

  const double  * getBaseSums(bool normalized = false)  const 
  { return normalized ? &base_sums_norm[0] : &base_sums[0]; } 
  const int* getBaseNAboveLevel(int level, bool normalized = false) const
  { return normalized ? &base_n_above_level_norm[level][0] : & base_n_above_level[level][0]; } 


  /** This will take a set of of values (indexed by segment) 
   *  and form groupings where all adjacent non-zero values are grouped together and the value
   *  is at all of those segments is the integral of the group (stored in counts). Optionally,
   *  will also fill a vector with the distribution of integrals. 
   *
   *  Returns the number of groupings. */ 
  int groupAdjacent(const double * vals_to_group, std::vector<std::vector<int> > *  groups  = 0, double* counts = 0, std::vector<double>  * distribution = 0) const; 

  int dumpNonZeroBases() const; 

  int makeMultiplicityTable(int level, bool blind = true, bool draw = false) const; 

private:
  Params p; 
  // I want assurance that the size of the vector won't change, just because.
  // We can't use `std::array` because it requires a known length at compile time.
  // The `fixed_size_vector` is an attempt to prevent length modification after construction
  // by exposing (hopefully) only the methods that don't mess with the capacity and size.
  template <typename T>
  class fixed_size_vector: private std::vector<T>{
  public:
    using std::vector<T>::at;
    using std::vector<T>::front;
    using std::vector<T>::back;
    using std::vector<T>::begin;
    using std::vector<T>::end;
    using std::vector<T>::size;
    using std::vector<T>::operator[];
    using std::vector<T>::operator=;
    using std::vector<T>::vector;
  };


  /** `AntarcticSegmentationScheme` divides up the stereographic map of the continent into discrete bins.
   * The alias `VecS` SUGGESTS that there should be `S` elements in the array,
   * but this is not enforced by the aliasing and is purely for readability.
   * The array length of `VecS` is actually determined by how the `fixed_size_vector` is constructed.
   * Note that after its construction, however,
   * no public method of `fixed_size_vector` can change the array length.
   * The i-th element of `VecS` should correspond to the i-th bin of the Antarctic stereographic map. 
   * (ie the elements are stored in ascending bin index).
   * Again, this is only a SUGGESTION and not enforced by the type alias.
   */
  template <typename T> using VecS = fixed_size_vector<T>;
  // Same as VecS, but B for "base" (as in manned stations) :)
  template <typename T> using VecB = fixed_size_vector<T>;
  template <typename T> using MatLxS = fixed_size_vector<VecS<T>>; // Matrix: L rows by S columns
  template <typename T> using MatLxB = fixed_size_vector<VecB<T>>;

  VecS<double>   ps; 
  MatLxS<double> ps_without_base;      /// like ps, but require that no base above level is contained
  VecS<double>   ps_norm;              /// like ps, but normalized so integral is 1 
  MatLxS<double> ps_norm_without_base; /// like ps_without_base, but normalized so integral is 1 

  VecS<double> max1_ps;      //maximum value
  VecS<double> max1_ps_norm; //max1_ps, but normalized so integral is 1 
  VecS<double> max2_ps;      //second to maximum value 
  VecS<double> max2_ps_norm; //max2_ps, but normalized so integral is 1 

  // these are all the sums of the square roots instead, needed for computing the overlaps properly
  VecS<double>   sqrt_ps; 
  MatLxS<double> sqrt_ps_without_base; 
  VecS<double>   sqrt_ps_norm; 
  MatLxS<double> sqrt_ps_norm_without_base;

  VecS<double> fraction_occluded; 

  MatLxS<int>    n_above_level; 
  MatLxS<int>    n_above_level_norm; 
  /** Like n_above_level, but 1/N_over_level_per_event is put in each bin,
   *  so that the number of contributing events can be reliably determined */
  MatLxS<double> wgt_above_level;
  MatLxS<double> wgt_above_level_norm;

  MatLxS<int>    n_above_level_without_base; 
  MatLxS<int>    n_above_level_without_base_norm; 
  MatLxS<double> wgt_above_level_without_base; 
  MatLxS<double> wgt_above_level_without_base_norm; 

  MatLxB<int>  base_n_above_level; ; 
  MatLxB<int>  base_n_above_level_norm; ; 
  VecB<double> base_sums; 
  VecB<double> base_sums_norm; 

  //guards the add method (everything else doesn't touch the internals) 
  TMutex m; //!
  // Note: //! tells ROOT to not store the mutex when we invoke TObject's Write() function.
  // Otherwise you'd see a weird error that goes like the following:
  // "Error in <TVirtualMutex::Streamer>: version id <=0 in ClassDef, dummy Streamer() called"


  ClassDefNV(ProbabilityMap, 1); 
}; 
}
}


#endif
