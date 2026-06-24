/* -*- c++ -*- ----------------------------------------------------------
   LAMMPS - Large-scale Atomic/Molecular Massively Parallel Simulator
   https://www.lammps.org/, Sandia National Laboratories
   LAMMPS development team: developers@lammps.org

   Copyright (2003) Sandia Corporation.  Under the terms of Contract
   DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government retains
   certain rights in this software.  This software is distributed under
   the GNU General Public License.

   See the README file in the top-level LAMMPS directory.
------------------------------------------------------------------------- */

/* ----------------------------------------------------------------------
   Contributing author: Matt Bettencourt (NVIDIA)
------------------------------------------------------------------------- */

#ifdef PAIR_CLASS
// clang-format off
PairStyle(mliap/kk,PairMLIAPKokkos<LMPDeviceType>);
PairStyle(mliap/kk/device,PairMLIAPKokkos<LMPDeviceType>);
PairStyle(mliap/kk/host,PairMLIAPKokkos<LMPHostType>);
// clang-format off
#else

#ifndef LMP_PAIR_MLIAP_KOKKOS_H
#define LMP_PAIR_MLIAP_KOKKOS_H

#include "pair_mliap.h"
#include "pair_kokkos.h"
#include "kokkos_type.h"
#include "kokkos_base.h"
#include "comm.h"

#include <variant>

namespace LAMMPS_NS {

template<class DeviceType>
class PairMLIAPKokkos : public PairMLIAP, public KokkosBase  {
public:
  typedef DeviceType device_type;
  typedef ArrayTypes<DeviceType> AT;

  PairMLIAPKokkos(class LAMMPS*);
  ~PairMLIAPKokkos() override;
  void settings(int narg, char ** arg) override;
  void init_style() override;

  void compute(int, int) override;
  void e_tally(MLIAPData* data);

  void allocate() override;

  void coeff(int narg, char **arg) override;

  //Outward facing functions to be invoked by the ML layer via MLIAPDataKokkosDevice
  template <typename CommType>
  int forward_comm(CommType* copy_from, CommType* copy_to, const int vec_len);
  template <typename CommType>
  int reverse_comm(CommType* copy_from, CommType* copy_to, const int vec_len);


  //Virtual functions overwriting the kokkos virtual functions in Pair. The
  //virtual functions call the templated versions using the work-around cache
  //variables below
  int pack_forward_comm_kokkos(int nv, DAT::tdual_int_1d iii, DAT::tdual_double_1d &fill,
                               int int2, int *intp) override;
  template <typename CommType>
  int pack_forward_comm_kokkos(int nv, DAT::tdual_int_1d iii, DAT::tdual_double_1d &fill,
                               int int2, int *intp, CommType *copy_to);
  int pack_forward_comm(int, int *, double *, int, int *) override;
  template <typename CommType>
  int pack_forward_comm(int, int *, double *, int, int *, CommType *copy_to) ;

  void unpack_forward_comm_kokkos(int nv, int first_up, DAT::tdual_double_1d& fill) override;
  template <typename CommType>
  void unpack_forward_comm_kokkos(int nv, int first_up, DAT::tdual_double_1d& fill, CommType *copy_to);

  void unpack_forward_comm(int, int, double *) override;
  template <typename CommType>
  void unpack_forward_comm(int, int, double *, CommType *copy_to);

  int pack_reverse_comm_kokkos(int, int, DAT::tdual_double_1d&) override;
  template <typename CommType>
  int pack_reverse_comm_kokkos(int, int, DAT::tdual_double_1d&, CommType *copy_to);

  int pack_reverse_comm(int, int, double *) override;
  template <typename CommType>
  int pack_reverse_comm(int, int, double *,CommType *copy_to);

  void unpack_reverse_comm_kokkos(int, DAT::tdual_int_1d idx,DAT::tdual_double_1d &buf) override;
  template <typename CommType>
  void unpack_reverse_comm_kokkos(int, DAT::tdual_int_1d idx,DAT::tdual_double_1d &buf, CommType *copy_to);
  void unpack_reverse_comm(int, int *, double *)override;
  template <typename CommType>
  void unpack_reverse_comm(int, int *, double *,CommType *copy_to);


  // Variables to store to/from pointers and types between
  // forward_comm/reverse_comm and virutal functions. Ugly work-around which
  // could be partially be removed by templating LAMMPS comms on float type
  std::variant<float*, double*> copy_to, copy_from;
  enum class COMM_TYPE {FLOAT=0, DOUBLE, UNSET} comm_type;
  int vec_len;

 public:
  // Optional torch-provided HIP stream so the ghost-exchange kernels run on the
  // SAME (capturable) stream as the torch model -> enables HIP-graph capture of the
  // whole mliap force callback. nullptr = default stream (current behavior).
  void *exch_stream = nullptr;
#ifdef KOKKOS_ENABLE_HIP
  // CACHED exec-space instance wrapping exch_stream. Constructing a fresh
  // Kokkos::HIP(stream) per call lazily allocates per-instance scratch on first launch
  // -- an illegal hipMalloc if that first launch happens during HIP-graph capture. So
  // we build the instance ONCE (only when the stream pointer changes) and reuse it; the
  // scratch is then primed by the warmup launches (same stream) BEFORE capture.
  DeviceType exch_inst_ {};
  bool exch_inst_set_ = false;
#endif
  void set_exch_stream(void *s) {
#ifdef KOKKOS_ENABLE_HIP
    if constexpr (std::is_same_v<DeviceType, Kokkos::HIP>) {
      if (s != exch_stream) {        // (re)build only on change -> none during capture
        exch_stream = s;
        exch_inst_set_ = (s != nullptr);
        if (s) exch_inst_ = DeviceType(static_cast<hipStream_t>(s));
      }
      return;
    }
#endif
    exch_stream = s;
  }
  // exec-space instance on exch_stream (or the default instance when unset).
  // IMPORTANT: only honor the caller stream at a SINGLE rank. At nprocs>1 the exchange
  // does GPU-aware MPI whose ordering fences (CommKokkos) target the DEFAULT execution
  // space; running the pack/unpack on a different stream would let MPI read the send
  // buffer before the pack completes -> stale ghosts -> lost atoms. So fall back to the
  // default instance for >1 rank (matches the original, correct behavior).
  DeviceType exch_exec() const {
#ifdef KOKKOS_ENABLE_HIP
    if constexpr (std::is_same_v<DeviceType, Kokkos::HIP>) {
      if (exch_inst_set_ && comm->nprocs == 1) return exch_inst_;
    }
#endif
    return DeviceType();
  }

  typename AT::t_kkfloat_1d_3_lr_randomread x;
  typename AT::t_kkfloat_1d_3_randomread v;
  typename AT::t_kkacc_1d_3 f;
  DAT::tdual_int_1d k_map;
  DAT::tdual_double_2d_lr k_cutsq;
  DAT::tdual_double_2d_lr k_cutghost;
  DAT::tdual_int_2d_lr k_setflag;
  DAT::tdual_double_1d k_eatom;
  DAT::tdual_double_2d_lr k_vatom;


  friend void pair_virial_fdotr_compute<PairMLIAPKokkos>(PairMLIAPKokkos*);
};

}
#endif
#endif
