#if _OPENMP >= 202011
#define master masked
#endif

Module olam_mpi_atm

  use iso_fortran_env, only: i1 => int8

#ifdef OLAM_MPI
  use mpi_f08,       only: MPI_Request, MPI_Datatype
  use iso_c_binding, only: c_ptr, c_size_t, c_loc
#endif

  implicit none (external, type)
  private

  integer, parameter :: itag_w = 1
  integer, parameter :: itag_v = 2
  integer, parameter :: itag_m = 3

  integer, public :: nsends_v, nrecvs_v
  integer, public :: nsends_w, nrecvs_w
  integer, public :: nsends_m, nrecvs_m

  Type nodebuffs
     integer(i1), allocatable :: buff(:)
     integer,     allocatable :: ipts(:)
     integer,     allocatable :: run_start(:)
     integer,     allocatable :: run_len(:)
     integer                  :: nruns   =  0
     integer                  :: nbytes  =  0
     integer                  :: jend    =  0
     integer                  :: iremote = -1
  End Type nodebuffs

  type(nodebuffs), public, allocatable :: send_w(:), recv_w(:)
  type(nodebuffs), public, allocatable :: send_v(:), recv_v(:)
  type(nodebuffs), public, allocatable :: send_m(:), recv_m(:)

#ifdef OLAM_MPI
  ! There are 2 sets of send/recv requests because the next send/recvs are
  ! incrementally posted before we are finished processing all of the previous
  ! send/recvs

  integer                        :: icurr_v = 1
  integer                        :: inext_v = 2
  type(MPI_Request), allocatable :: ireqr_v(:,:)
  type(MPI_Request), allocatable :: ireqs_v(:,:)

  integer                        :: icurr_m = 1
  integer                        :: inext_m = 2
  type(MPI_Request), allocatable :: ireqr_m(:,:)
  type(MPI_Request), allocatable :: ireqs_m(:,:)

  integer                        :: icurr_w = 1
  integer                        :: inext_w = 2
  type(MPI_Request), allocatable :: ireqr_w(:,:)
  type(MPI_Request), allocatable :: ireqs_w(:,:)

  interface
     function c_memcpy(dst, src, n) bind(C, name="memcpy") result(res)
       import,            only: c_ptr, c_size_t
       type(c_ptr),       value :: dst
       type(c_ptr),       value :: src
       integer(c_size_t), value :: n
       type(c_ptr)              :: res
     end function c_memcpy
  end interface

  interface OLAM_pack
     module procedure pack_int_0d
     module procedure pack_real_0d
     module procedure pack_dble_0d
     module procedure pack_int_1d
     module procedure pack_real_1d
     module procedure pack_dble_1d
     module procedure pack_int_2d
     module procedure pack_real_2d
     module procedure pack_dble_2d
     module procedure pack_int_3d
     module procedure pack_real_3d
     module procedure pack_dble_3d
  end interface OLAM_pack

  interface OLAM_unpack
     module procedure unpack_int_0d
     module procedure unpack_real_0d
     module procedure unpack_dble_0d
     module procedure unpack_int_1d
     module procedure unpack_real_1d
     module procedure unpack_dble_1d
     module procedure unpack_int_2d
     module procedure unpack_real_2d
     module procedure unpack_dble_2d
     module procedure unpack_int_3d
     module procedure unpack_real_3d
     module procedure unpack_dble_3d
  end interface OLAM_unpack
#endif

  public :: olam_mpi_atm_start, olam_mpi_atm_stop, &
            mpi_send_w, mpi_send_m, mpi_send_v, &
            mpi_recv_w, mpi_recv_m, mpi_recv_v

Contains

!===============================================================================

subroutine olam_mpi_atm_start()

#ifdef OLAM_MPI
  use var_tables, only: nvar_par
  use mem_grid,   only: mza, mwa, mva, mma
  use mem_para,   only: nbytes_int, nbytes_real, nbytes_real8, MPI_COMM_OLAM
  use mpi_f08
#endif

  implicit none (external, type)

#ifdef OLAM_MPI
  integer :: jrecv, jsend, nv
  integer :: nbytes_per_iw
  integer :: nbytes_per_iv
  integer :: nbytes_per_im
  integer :: nb, bl, ds, i

  integer, allocatable :: blocklen(:), clen(:)
  integer, allocatable :: displace(:), cdsp(:)

  type   (MPI_Datatype)     :: mtype
  integer(MPI_Address_kind) :: lb, ub

  allocate( ireqs_w(nsends_w,2) ) ; ireqs_w = MPI_REQUEST_NULL
  allocate( ireqr_w(nrecvs_w,2) ) ; ireqr_w = MPI_REQUEST_NULL

  allocate( ireqs_v(nsends_v,2) ) ; ireqs_v = MPI_REQUEST_NULL
  allocate( ireqr_v(nrecvs_v,2) ) ; ireqr_v = MPI_REQUEST_NULL

  allocate( ireqs_m(nsends_m,2) ) ; ireqs_m = MPI_REQUEST_NULL
  allocate( ireqr_m(nrecvs_m,2) ) ; ireqr_m = MPI_REQUEST_NULL

  ! Compute W communication buffer sizes

  nv = max(nvar_par, 20)

  nbytes_per_iw =  2 * mza * nbytes_real8 &
                + nv * mza * nbytes_real

  do jrecv = 1, nrecvs_w
     recv_w(jrecv)%nbytes = recv_w(jrecv)%jend * nbytes_per_iw
     allocate( recv_w(jrecv)%buff( recv_w(jrecv)%nbytes ) )
     call compute_runs(recv_w(jrecv)%ipts, recv_w(jrecv)%jend, &
                       recv_w(jrecv)%nruns, recv_w(jrecv)%run_start, recv_w(jrecv)%run_len)
  enddo

  do jsend = 1, nsends_w
     send_w(jsend)%nbytes = send_w(jsend)%jend * nbytes_per_iw
     allocate( send_w(jsend)%buff( send_w(jsend)%nbytes ) )
     call compute_runs(send_w(jsend)%ipts, send_w(jsend)%jend, &
                       send_w(jsend)%nruns, send_w(jsend)%run_start, send_w(jsend)%run_len)
  enddo

  ! Compute V communication buffer sizes

  nbytes_per_iv = 3       * nbytes_int &
                + 4 * mza * nbytes_real

  do jrecv = 1, nrecvs_v
     recv_v(jrecv)%nbytes  = recv_v(jrecv)%jend * nbytes_per_iv
     allocate( recv_v(jrecv)%buff( recv_v(jrecv)%nbytes ) )
     call compute_runs(recv_v(jrecv)%ipts, recv_v(jrecv)%jend, &
                       recv_v(jrecv)%nruns, recv_v(jrecv)%run_start, recv_v(jrecv)%run_len)
 enddo

  do jsend = 1, nsends_v
     send_v(jsend)%nbytes  = send_v(jsend)%jend * nbytes_per_iv
     allocate( send_v(jsend)%buff( send_v(jsend)%nbytes ) )
     call compute_runs(send_v(jsend)%ipts, send_v(jsend)%jend, &
                       send_v(jsend)%nruns, send_v(jsend)%run_start, send_v(jsend)%run_len)
  enddo

  ! Compute M communication buffer sizes

  nbytes_per_im = 2 * mza * nbytes_real

  do jrecv = 1, nrecvs_m
     recv_m(jrecv)%nbytes  = recv_m(jrecv)%jend * nbytes_per_im
     allocate( recv_m(jrecv)%buff( recv_m(jrecv)%nbytes ) )
     call compute_runs(recv_m(jrecv)%ipts, recv_m(jrecv)%jend, &
                       recv_m(jrecv)%nruns, recv_m(jrecv)%run_start, recv_m(jrecv)%run_len)
  enddo

  do jsend = 1, nsends_m
     send_m(jsend)%nbytes  = send_m(jsend)%jend * nbytes_per_im
     allocate( send_m(jsend)%buff( send_m(jsend)%nbytes ) )
     call compute_runs(send_m(jsend)%ipts, send_m(jsend)%jend, &
                       send_m(jsend)%nruns, send_m(jsend)%run_start, send_m(jsend)%run_len)
  enddo

  ! Pre-post MPI non-blocking receives

  do jrecv = 1, nrecvs_v

     call MPI_Irecv(recv_v(jrecv)%buff, recv_v(jrecv)%nbytes, MPI_BYTE, &
                    recv_v(jrecv)%iremote, itag_v, MPI_COMM_OLAM,       &
                    ireqr_v(jrecv,inext_v))
  enddo

  do jrecv = 1, nrecvs_m

     call MPI_Irecv(recv_m(jrecv)%buff, recv_m(jrecv)%nbytes, MPI_BYTE, &
                    recv_m(jrecv)%iremote, itag_m, MPI_COMM_OLAM,       &
                    ireqr_m(jrecv,inext_m))
  enddo

  do jrecv = 1, nrecvs_w

     call MPI_Irecv(recv_w(jrecv)%buff, recv_w(jrecv)%nbytes, MPI_BYTE, &
                    recv_w(jrecv)%iremote, itag_w, MPI_COMM_OLAM,       &
                    ireqr_w(jrecv,inext_w))
  enddo
#endif

end subroutine olam_mpi_atm_start

!===============================================================================

subroutine mpi_send_v(rvara1,   rvara2,   rvara3,  rvara4, &
                      i1dvara1, i1dvara2, i1dvara3 )

! Subroutine to perform a parallel MPI send of a "V group" of field variables

#ifdef OLAM_MPI
  use mpi_f08,   only: MPI_Isend, MPI_Waitany, MPI_Testsome, MPI_BYTE, &
                       MPI_STATUS_IGNORE, MPI_STATUSES_IGNORE
  use mem_para,  only: MPI_COMM_OLAM, myrank
  use misc_coms, only: nthreads
  !$ use omp_lib, only: omp_in_parallel
#endif

  use mem_grid, only: mza, mva

  implicit none (external, type)

  real,    optional, contiguous, intent(in) :: rvara1(:,:)
  real,    optional, contiguous, intent(in) :: rvara2(:,:)
  real,    optional, contiguous, intent(in) :: rvara3(:,:)
  real,    optional, contiguous, intent(in) :: rvara4(:,:)
  integer, optional, contiguous, intent(in) :: i1dvara1(:)
  integer, optional, contiguous, intent(in) :: i1dvara2(:)
  integer, optional, contiguous, intent(in) :: i1dvara3(:)

#ifdef OLAM_MPI

  integer       :: ipos, j, jsend
  logical, save :: firstime = .true.
  !$ integer    :: jtmp, n_posted, ncomp, k
  !$ integer    :: isize(16,nsends_v), indices(nsends_v)
  !$ logical    :: posted(nsends_v)

  if (nsends_v == 0) return

  !$ if (nthreads > 1) then
  !$    if (omp_in_parallel()) then
  !$omp    master
  !$       if (nsends_v > 1) then
  !$          call send_parallel()
  !$       else
  !$          call send_serial()
  !$       endif
  !$       icurr_v = mod(icurr_v,2) + 1
  !$       inext_v = mod(inext_v,2) + 1
  !$       if (firstime) firstime = .false.
  !$omp    end master
  !$omp    barrier
  !$    else
  !$       if (nsends_v > 1) then
  !$omp       parallel shared(isize)
  !$omp       master
  !$             call send_parallel()
  !$omp       end master
  !$omp       end parallel
  !$       else
  !$          call send_serial()
  !$       endif
  !$       icurr_v = mod(icurr_v,2) + 1
  !$       inext_v = mod(inext_v,2) + 1
  !$       if (firstime) firstime = .false.
  !$    endif
  !$ else

     call send_serial()

     icurr_v = mod(icurr_v,2) + 1
     inext_v = mod(inext_v,2) + 1

     if (firstime) firstime = .false.

  !$ endif

contains

  subroutine send_serial()
    implicit none (external, type)
    do j = 1, nsends_v
       if (firstime) then
          jsend = j
       else
          ! Make sure previous send is finished
          call MPI_Waitany(nsends_v, ireqs_v(:,icurr_v), jsend, MPI_STATUS_IGNORE)
       endif

       call pack_buf(jsend, ipos)

       call MPI_Isend(send_v(jsend)%buff, ipos, MPI_BYTE, &
                      send_v(jsend)%iremote, itag_v, MPI_COMM_OLAM, &
                      ireqs_v(jsend,inext_v))
    enddo
  end subroutine send_serial

  !$ subroutine send_parallel()
  !$   implicit none (external, type)
  !$   isize(1,:) = -1
  !$   posted(:)  = .false.
  !$   jtmp       = 0
  !$   n_posted   = 0
  !$
  !$   if (firstime) then
  !$      do jsend = 1, nsends_v
  !$omp       task firstprivate(jsend) private(ipos) shared(isize)
  !$            call pack_buf(jsend, ipos)
  !$omp         atomic write release
  !$            isize(1,jsend) = ipos
  !$omp       end task
  !$      enddo
  !$      jtmp = nsends_v
  !$   endif
  !$
  !$   do while (jtmp < nsends_v .or. n_posted < nsends_v)
  !$      if (jtmp < nsends_v) then
  !$         call MPI_Testsome(nsends_v, ireqs_v(:,icurr_v), ncomp, indices, MPI_STATUSES_IGNORE)
  !$         if (ncomp > 0) then
  !$            do k = 1, ncomp
  !$               jsend = indices(k)
  !$               jtmp  = jtmp + 1
  !$omp            task firstprivate(jsend) private(ipos) shared(isize)
  !$                  call pack_buf(jsend, ipos)
  !$omp               atomic write release
  !$                  isize(1,jsend) = ipos
  !$omp            end task
  !$            enddo
  !$         endif
  !$      endif
  !$
  !$      if (n_posted < jtmp) then
  !$         do j = 1, nsends_v
  !$            if (posted(j)) cycle
  !$omp         atomic read acquire
  !$            ipos = isize(1,j)
  !$            if (ipos < 0) cycle
  !$            posted(j) = .true.
  !$            n_posted  = n_posted + 1
  !$            call MPI_Isend(send_v(j)%buff, ipos, MPI_BYTE, &
  !$                           send_v(j)%iremote, itag_v, MPI_COMM_OLAM, &
  !$                           ireqs_v(j,inext_v))
  !$         enddo
  !$      endif
  !$omp   taskyield
  !$   enddo
  !$ end subroutine send_parallel

  subroutine pack_buf(js, ipos)
    implicit none (external, type)
    integer, intent(in)  :: js
    integer, intent(out) :: ipos

    ipos = 0
    if (present(rvara1))   call OLAM_Pack(rvara1,   send_v(js), ipos)
    if (present(rvara2))   call OLAM_Pack(rvara2,   send_v(js), ipos)
    if (present(rvara3))   call OLAM_Pack(rvara3,   send_v(js), ipos)
    if (present(rvara4))   call OLAM_Pack(rvara4,   send_v(js), ipos)
    if (present(i1dvara1)) call OLAM_Pack(i1dvara1, send_v(js), ipos)
    if (present(i1dvara2)) call OLAM_Pack(i1dvara2, send_v(js), ipos)
    if (present(i1dvara3)) call OLAM_Pack(i1dvara3, send_v(js), ipos)

  end subroutine pack_buf
#endif

end subroutine mpi_send_v

!=============================================================================

subroutine mpi_send_m(rvara1, rvara2, r1dvara1, i1dvara1)

#ifdef OLAM_MPI
  use mpi_f08,   only: MPI_Isend, MPI_Waitany, MPI_Testsome, MPI_BYTE, &
                       MPI_STATUS_IGNORE, MPI_STATUSES_IGNORE
  use mem_para,  only: MPI_COMM_OLAM
  use misc_coms, only: nthreads
  !$ use omp_lib, only: omp_in_parallel
#endif

  implicit none (external, type)

  real,    optional, contiguous, intent(in) :: rvara1(:,:)
  real,    optional, contiguous, intent(in) :: rvara2(:,:)
  real,    optional, contiguous, intent(in) :: r1dvara1(:)
  integer, optional, contiguous, intent(in) :: i1dvara1(:)

#ifdef OLAM_MPI

  integer       :: ipos, j, jsend
  logical, save :: firstime = .true.
  !$ integer    :: jtmp, n_posted, ncomp, k
  !$ integer    :: isize(16,nsends_m), indices(nsends_m)
  !$ logical    :: posted(nsends_m)

  if (nsends_m == 0) return

  !$ if (nthreads > 1) then
  !$    if (omp_in_parallel()) then
  !$omp    master
  !$       if (nsends_m > 1) then
  !$          call send_parallel()
  !$       else
  !$          call send_serial()
  !$       endif
  !$       icurr_m = mod(icurr_m,2) + 1
  !$       inext_m = mod(inext_m,2) + 1
  !$       if (firstime) firstime = .false.
  !$omp    end master
  !$omp    barrier
  !$    else
  !$       if (nsends_m > 1) then
  !$omp       parallel shared(isize)
  !$omp       master
  !$             call send_parallel()
  !$omp       end master
  !$omp       end parallel
  !$       else
  !$          call send_serial()
  !$       endif
  !$       icurr_m = mod(icurr_m,2) + 1
  !$       inext_m = mod(inext_m,2) + 1
  !$       if (firstime) firstime = .false.
  !$    endif
  !$ else

     call send_serial()

     icurr_m = mod(icurr_m,2) + 1
     inext_m = mod(inext_m,2) + 1

     if (firstime) firstime = .false.

  !$ endif

contains

  subroutine send_serial()
    implicit none (external, type)
    do j = 1, nsends_m
       if (firstime) then
          jsend = j
       else
          ! Make sure previous send is finished
          call MPI_Waitany(nsends_m, ireqs_m(:,icurr_m), jsend, MPI_STATUS_IGNORE)
       endif

       call pack_buf(jsend, ipos)

       call MPI_Isend(send_m(jsend)%buff, ipos, MPI_BYTE, &
                      send_m(jsend)%iremote, itag_m, MPI_COMM_OLAM, &
                      ireqs_m(jsend,inext_m))
    enddo
  end subroutine send_serial

  !$ subroutine send_parallel()
  !$   implicit none (external, type)
  !$   isize(1,:) = -1
  !$   posted(:)  = .false.
  !$   jtmp       = 0
  !$   n_posted   = 0
  !$
  !$   if (firstime) then
  !$      do jsend = 1, nsends_m
  !$omp       task firstprivate(jsend) private(ipos) shared(isize)
  !$            call pack_buf(jsend, ipos)
  !$omp         atomic write release
  !$            isize(1,jsend) = ipos
  !$omp       end task
  !$      enddo
  !$      jtmp = nsends_m
  !$   endif
  !$
  !$   do while (jtmp < nsends_m .or. n_posted < nsends_m)
  !$      if (jtmp < nsends_m) then
  !$         call MPI_Testsome(nsends_m, ireqs_m(:,icurr_m), ncomp, indices, MPI_STATUSES_IGNORE)
  !$         if (ncomp > 0) then
  !$            do k = 1, ncomp
  !$               jsend = indices(k)
  !$               jtmp  = jtmp + 1
  !$omp            task firstprivate(jsend) private(ipos) shared(isize)
  !$                  call pack_buf(jsend, ipos)
  !$omp               atomic write release
  !$                  isize(1,jsend) = ipos
  !$omp            end task
  !$            enddo
  !$         endif
  !$      endif
  !$
  !$      if (n_posted < jtmp) then
  !$         do j = 1, nsends_m
  !$            if (posted(j)) cycle
  !$omp         atomic read acquire
  !$            ipos = isize(1,j)
  !$            if (ipos < 0) cycle
  !$            posted(j) = .true.
  !$            n_posted  = n_posted + 1
  !$            call MPI_Isend(send_m(j)%buff, ipos, MPI_BYTE, &
  !$                           send_m(j)%iremote, itag_m, MPI_COMM_OLAM, &
  !$                           ireqs_m(j,inext_m))
  !$         enddo
  !$      endif
  !$omp   taskyield
  !$   enddo
  !$ end subroutine send_parallel

  subroutine pack_buf(js, ipos)
    implicit none (external, type)
    integer, intent(in)  :: js
    integer, intent(out) :: ipos

    ipos = 0
    if (present(rvara1))   call OLAM_Pack(rvara1,   send_m(js), ipos)
    if (present(rvara2))   call OLAM_Pack(rvara2,   send_m(js), ipos)
    if (present(r1dvara1)) call OLAM_Pack(r1dvara1, send_m(js), ipos)
    if (present(i1dvara1)) call OLAM_Pack(i1dvara1, send_m(js), ipos)

  end subroutine pack_buf
#endif

end subroutine mpi_send_m

!=============================================================================

subroutine mpi_send_w(rvara1,   rvara2,   rvara3,   rvara4,   rvara5,   &
                      rvara6,   rvara7,   rvara8,   rvara9,   rvara10,  &
                      r1dvara1, r1dvara2, r1dvara3, r1dvara4, r3dvara1, &
                      r3dvara2, dvara1,   dvara2,   d1dvara1, d1dvara2, &
                      ivara1,   ivara2,   i1dvara1, i1dvara2, i1dvara3, &
                      scalars   )

! Subroutine to perform a parallel MPI send of a "W group" or "S group"
! of field variables

#ifdef OLAM_MPI
  use mpi_f08,   only: MPI_Isend, MPI_Waitany, MPI_Testsome, MPI_BYTE, &
                       MPI_STATUS_IGNORE, MPI_STATUSES_IGNORE
  use mem_para,  only: MPI_COMM_OLAM
  use misc_coms, only: nthreads
  !$ use omp_lib, only: omp_in_parallel
#endif

  use iso_fortran_env, only: r8=>real64
  use var_tables,      only: nvar_par, vtab_r, nptonv
  use mem_grid,        only: mza, mwa, lsw, nsw_max

  implicit none (external, type)

  real, optional, contiguous, intent(in) :: rvara1 (:,:)
  real, optional, contiguous, intent(in) :: rvara2 (:,:)
  real, optional, contiguous, intent(in) :: rvara3 (:,:)
  real, optional, contiguous, intent(in) :: rvara4 (:,:)
  real, optional, contiguous, intent(in) :: rvara5 (:,:)
  real, optional, contiguous, intent(in) :: rvara6 (:,:)
  real, optional, contiguous, intent(in) :: rvara7 (:,:)
  real, optional, contiguous, intent(in) :: rvara8 (:,:)
  real, optional, contiguous, intent(in) :: rvara9 (:,:)
  real, optional, contiguous, intent(in) :: rvara10(:,:)

  real, optional, contiguous, intent(in) :: r1dvara1(:)
  real, optional, contiguous, intent(in) :: r1dvara2(:)
  real, optional, contiguous, intent(in) :: r1dvara3(:)
  real, optional, contiguous, intent(in) :: r1dvara4(:)

  real, optional, contiguous, intent(in) :: r3dvara1(:,:,:)
  real, optional, contiguous, intent(in) :: r3dvara2(:,:,:)

  real(r8), optional, contiguous, intent(in) :: dvara1(:,:)
  real(r8), optional, contiguous, intent(in) :: dvara2(:,:)

  real(r8), optional, contiguous, intent(in) :: d1dvara1(:)
  real(r8), optional, contiguous, intent(in) :: d1dvara2(:)

  integer, optional, contiguous, intent(in) :: ivara1(:,:)
  integer, optional, contiguous, intent(in) :: ivara2(:,:)

  integer, optional, contiguous, intent(in) :: i1dvara1(:)
  integer, optional, contiguous, intent(in) :: i1dvara2(:)
  integer, optional, contiguous, intent(in) :: i1dvara3(:)

  character(1), optional, intent(in) :: scalars

#ifdef OLAM_MPI

  integer       :: ipos, j, jsend
  logical, save :: firstime = .true.
  !$ integer    :: jtmp, n_posted, ncomp, k
  !$ integer    :: isize(16,nsends_w), indices(nsends_w)
  !$ logical    :: posted(nsends_w)

  if (nsends_w == 0) return

  !$ if (nthreads > 1) then
  !$    if (omp_in_parallel()) then
  !$omp    master
  !$       if (nsends_w > 1) then
  !$          call send_parallel()
  !$       else
  !$          call send_serial()
  !$       endif
  !$       icurr_w = mod(icurr_w,2) + 1
  !$       inext_w = mod(inext_w,2) + 1
  !$       if (firstime) firstime = .false.
  !$omp    end master
  !$omp    barrier
  !$    else
  !$       if (nsends_w > 1) then
  !$omp       parallel shared(isize)
  !$omp       master
  !$             call send_parallel()
  !$omp       end master
  !$omp       end parallel
  !$       else
  !$          call send_serial()
  !$       endif
  !$       icurr_w = mod(icurr_w,2) + 1
  !$       inext_w = mod(inext_w,2) + 1
  !$       if (firstime) firstime = .false.
  !$    endif
  !$ else

     call send_serial()

     icurr_w = mod(icurr_w,2) + 1
     inext_w = mod(inext_w,2) + 1

     if (firstime) firstime = .false.

  !$ endif

contains

  subroutine send_serial()
    implicit none (external, type)
    do j = 1, nsends_w
       if (firstime) then
          jsend = j
       else
          ! Make sure previous send is finished
          call MPI_Waitany(nsends_w, ireqs_w(:,icurr_w), jsend, MPI_STATUS_IGNORE)
       endif

       call pack_buf(jsend, ipos)

       call MPI_Isend(send_w(jsend)%buff, ipos, MPI_BYTE, &
                      send_w(jsend)%iremote, itag_w, MPI_COMM_OLAM, &
                      ireqs_w(jsend,inext_w))
    enddo
  end subroutine send_serial

  !$ subroutine send_parallel()
  !$   implicit none (external, type)
  !$   isize(1,:) = -1
  !$   posted(:)  = .false.
  !$   jtmp       = 0
  !$   n_posted   = 0
  !$
  !$   if (firstime) then
  !$      do jsend = 1, nsends_w
  !$omp       task firstprivate(jsend) private(ipos) shared(isize)
  !$            call pack_buf(jsend, ipos)
  !$omp         atomic write release
  !$            isize(1,jsend) = ipos
  !$omp       end task
  !$      enddo
  !$      jtmp = nsends_w
  !$   endif
  !$
  !$   do while (jtmp < nsends_w .or. n_posted < nsends_w)
  !$      if (jtmp < nsends_w) then
  !$         call MPI_Testsome(nsends_w, ireqs_w(:,icurr_w), ncomp, indices, MPI_STATUSES_IGNORE)
  !$         if (ncomp > 0) then
  !$            do k = 1, ncomp
  !$               jsend = indices(k)
  !$               jtmp  = jtmp + 1
  !$omp            task firstprivate(jsend) private(ipos) shared(isize)
  !$                  call pack_buf(jsend, ipos)
  !$omp               atomic write release
  !$                  isize(1,jsend) = ipos
  !$omp            end task
  !$            enddo
  !$         endif
  !$      endif
  !$
  !$      if (n_posted < jtmp) then
  !$         do j = 1, nsends_w
  !$            if (posted(j)) cycle
  !$omp         atomic read acquire
  !$            ipos = isize(1,j)
  !$            if (ipos < 0) cycle
  !$            posted(j) = .true.
  !$            n_posted  = n_posted + 1
  !$            call MPI_Isend(send_w(j)%buff, ipos, MPI_BYTE, &
  !$                           send_w(j)%iremote, itag_w, MPI_COMM_OLAM, &
  !$                           ireqs_w(j,inext_w))
  !$         enddo
  !$      endif
  !$omp   taskyield
  !$   enddo
  !$ end subroutine send_parallel

  subroutine pack_buf(js, ipos)
    implicit none (external, type)
    integer, intent(in)  :: js
    integer, intent(out) :: ipos
    integer :: i, ivar

    ipos = 0

    if (present(rvara1))   call OLAM_Pack(rvara1,   send_w(js), ipos)
    if (present(rvara2))   call OLAM_Pack(rvara2,   send_w(js), ipos)
    if (present(rvara3))   call OLAM_Pack(rvara3,   send_w(js), ipos)
    if (present(rvara4))   call OLAM_Pack(rvara4,   send_w(js), ipos)
    if (present(rvara5))   call OLAM_Pack(rvara5,   send_w(js), ipos)
    if (present(rvara6))   call OLAM_Pack(rvara6,   send_w(js), ipos)
    if (present(rvara7))   call OLAM_Pack(rvara7,   send_w(js), ipos)
    if (present(rvara8))   call OLAM_Pack(rvara8,   send_w(js), ipos)
    if (present(rvara9))   call OLAM_Pack(rvara9,   send_w(js), ipos)
    if (present(rvara10))  call OLAM_Pack(rvara10,  send_w(js), ipos)

    if (present(r1dvara1)) call OLAM_Pack(r1dvara1, send_w(js), ipos)
    if (present(r1dvara2)) call OLAM_Pack(r1dvara2, send_w(js), ipos)
    if (present(r1dvara3)) call OLAM_Pack(r1dvara3, send_w(js), ipos)
    if (present(r1dvara4)) call OLAM_Pack(r1dvara4, send_w(js), ipos)

    if (present(r3dvara1)) call OLAM_Pack(r3dvara1, send_w(js), ipos)
    if (present(r3dvara2)) call OLAM_Pack(r3dvara2, send_w(js), ipos)

    if (present(dvara1))   call OLAM_Pack(dvara1,   send_w(js), ipos)
    if (present(dvara2))   call OLAM_Pack(dvara2,   send_w(js), ipos)

    if (present(d1dvara1)) call OLAM_Pack(d1dvara1, send_w(js), ipos)
    if (present(d1dvara2)) call OLAM_Pack(d1dvara2, send_w(js), ipos)

    if (present(ivara1))   call OLAM_Pack(ivara1,   send_w(js), ipos)
    if (present(ivara2))   call OLAM_Pack(ivara2,   send_w(js), ipos)

    if (present(i1dvara1)) call OLAM_Pack(i1dvara1, send_w(js), ipos)
    if (present(i1dvara2)) call OLAM_Pack(i1dvara2, send_w(js), ipos)
    if (present(i1dvara3)) call OLAM_Pack(i1dvara3, send_w(js), ipos)

    if (present(scalars)) then
       do i = 1, nvar_par
          ivar = nptonv(i)
          call OLAM_Pack(vtab_r(ivar)%rvar2_p, send_w(js), ipos)
       enddo
    endif

  end subroutine pack_buf
#endif

end subroutine mpi_send_w

!=============================================================================

subroutine mpi_recv_v(rvara1,   rvara2,   rvara3,  rvara4, &
                      i1dvara1, i1dvara2, i1dvara3 )

! Subroutine to perform a parallel MPI receive of a "V group"
! of field variables

#ifdef OLAM_MPI
  use mpi_f08,   only: MPI_Status, MPI_Waitany, MPI_Testsome, MPI_BYTE, MPI_Irecv, &
                       MPI_Get_count
  use mem_para,  only: MPI_COMM_OLAM, myrank
  use misc_coms, only: nthreads
  !$ use omp_lib, only: omp_in_parallel
#endif

  use mem_grid, only: mza, mva

  implicit none (external, type)

  real,    optional, contiguous, intent(inout) :: rvara1(:,:)
  real,    optional, contiguous, intent(inout) :: rvara2(:,:)
  real,    optional, contiguous, intent(inout) :: rvara3(:,:)
  real,    optional, contiguous, intent(inout) :: rvara4(:,:)
  integer, optional, contiguous, intent(inout) :: i1dvara1(:)
  integer, optional, contiguous, intent(inout) :: i1dvara2(:)
  integer, optional, contiguous, intent(inout) :: i1dvara3(:)

#ifdef OLAM_MPI

  integer          :: ipos, nsize, j, jrecv
  type(MPI_Status) :: status
  !$ integer       :: jtmp, n_posted, ncomp, k
  !$ integer       :: indices(nrecvs_v)
  !$ type(MPI_Status) :: statuses(nrecvs_v)
  !$ logical       :: ready(16,nrecvs_v), posted(nrecvs_v), is_ready

  if (nrecvs_v == 0) return

  !$ if (nthreads > 1) then
  !$    if (omp_in_parallel()) then
  !$omp    master
  !$       if (nrecvs_v > 1) then
  !$          call recv_parallel()
  !$       else
  !$          call recv_serial()
  !$       endif
  !$omp    end master
  !$omp    barrier
  !$    else
  !$       if (nrecvs_v > 1) then
  !$omp       parallel shared(ready)
  !$omp       master
  !$             call recv_parallel()
  !$omp       end master
  !$omp       end parallel
  !$       else
  !$          call recv_serial()
  !$       endif
  !$    endif
  !$ else

     call recv_serial()

  !$ endif

contains

  subroutine recv_serial()
    implicit none (external, type)
    do j = 1, nrecvs_v
       call MPI_Waitany(nrecvs_v, ireqr_v(:,icurr_v), jrecv, status)
       call MPI_Get_count(status, MPI_BYTE, nsize)

       call unpack_buf(jrecv, ipos)

       ! Check that recvs matched all of the sends!
       if (ipos /= nsize) write(*,'(1x,A,I0,1x,I0)') &
            "Error in mpi_recv_v: recv size does not match send ", ipos, nsize

       call MPI_Irecv(recv_v(jrecv)%buff, recv_v(jrecv)%nbytes, MPI_BYTE, &
                      recv_v(jrecv)%iremote, itag_v, MPI_COMM_OLAM,       &
                      ireqr_v(jrecv,inext_v))
    enddo
  end subroutine recv_serial

  !$ subroutine recv_parallel()
  !$   implicit none (external, type)
  !$   ready(1,:) = .false.
  !$   posted(:)  = .false.
  !$   jtmp       = 0
  !$   n_posted   = 0
  !$
  !$   do while (jtmp < nrecvs_v .or. n_posted < nrecvs_v)
  !$      if (jtmp < nrecvs_v) then
  !$         call MPI_Testsome(nrecvs_v, ireqr_v(:,icurr_v), ncomp, indices, statuses)
  !$         if (ncomp > 0) then
  !$            do k = 1, ncomp
  !$               jrecv = indices(k)
  !$               jtmp  = jtmp + 1
  !$               call MPI_Get_count(statuses(k), MPI_BYTE, nsize)
  !$
  !$omp            task firstprivate(jrecv,nsize) private(ipos) shared(ready)
  !$                  call unpack_buf(jrecv, ipos)
  !$                  if (ipos /= nsize) write(*,'(1x,A,I0,1x,I0)') &
  !$                       "Error in mpi_recv_v: recv size does not match send ", ipos, nsize
  !$omp               atomic write release
  !$                  ready(1,jrecv) = .true.
  !$omp            end task
  !$            enddo
  !$         endif
  !$      endif
  !$
  !$      if (n_posted < jtmp) then
  !$         do j = 1, nrecvs_v
  !$            if (posted(j)) cycle
  !$omp         atomic read acquire
  !$            is_ready = ready(1,j)
  !$            if (.not. is_ready) cycle
  !$            posted(j) = .true.
  !$            n_posted  = n_posted + 1
  !$            call MPI_Irecv(recv_v(j)%buff, recv_v(j)%nbytes, MPI_BYTE, &
  !$                           recv_v(j)%iremote, itag_v, MPI_COMM_OLAM,    &
  !$                           ireqr_v(j,inext_v))
  !$         enddo
  !$      endif
  !$omp   taskyield
  !$   enddo
  !$ end subroutine recv_parallel

  subroutine unpack_buf(jr, ipos)
    implicit none (external, type)
    integer, intent(in)  :: jr
    integer, intent(out) :: ipos

    ipos = 0
    if (present(rvara1))   call OLAM_Unpack(recv_v(jr), ipos, rvara1)
    if (present(rvara2))   call OLAM_Unpack(recv_v(jr), ipos, rvara2)
    if (present(rvara3))   call OLAM_Unpack(recv_v(jr), ipos, rvara3)
    if (present(rvara4))   call OLAM_Unpack(recv_v(jr), ipos, rvara4)
    if (present(i1dvara1)) call OLAM_Unpack(recv_v(jr), ipos, i1dvara1)
    if (present(i1dvara2)) call OLAM_Unpack(recv_v(jr), ipos, i1dvara2)
    if (present(i1dvara3)) call OLAM_Unpack(recv_v(jr), ipos, i1dvara3)
  end subroutine unpack_buf

#endif

end subroutine mpi_recv_v

!=============================================================================

subroutine mpi_recv_m(rvara1, rvara2, r1dvara1, i1dvara1)

! Subroutine to perform a parallel MPI receive of a "M group"
! of field variables

#ifdef OLAM_MPI
  use mpi_f08,   only: MPI_Status, MPI_Waitany, MPI_Testsome, MPI_BYTE, MPI_Irecv, &
                       MPI_Get_count
  use mem_para,  only: MPI_COMM_OLAM
  use misc_coms, only: nthreads
  !$ use omp_lib, only: omp_in_parallel
#endif

  implicit none (external, type)

  real,    optional, contiguous, intent(inout) :: rvara1(:,:)
  real,    optional, contiguous, intent(inout) :: rvara2(:,:)
  real,    optional, contiguous, intent(inout) :: r1dvara1(:)
  integer, optional, contiguous, intent(inout) :: i1dvara1(:)

#ifdef OLAM_MPI

  integer          :: ipos, nsize, j, jrecv
  type(MPI_Status) :: status
  !$ integer       :: jtmp, n_posted, ncomp, k
  !$ integer       :: indices(nrecvs_m)
  !$ type(MPI_Status) :: statuses(nrecvs_m)
  !$ logical       :: ready(16,nrecvs_m), posted(nrecvs_m), is_ready

  if (nrecvs_m == 0) return

  !$ if (nthreads > 1) then
  !$    if (omp_in_parallel()) then
  !$omp    master
  !$       if (nrecvs_m > 1) then
  !$          call recv_parallel()
  !$       else
  !$          call recv_serial()
  !$       endif
  !$omp    end master
  !$omp    barrier
  !$    else
  !$       if (nrecvs_m > 1) then
  !$omp       parallel shared(ready)
  !$omp       master
  !$             call recv_parallel()
  !$omp       end master
  !$omp       end parallel
  !$       else
  !$          call recv_serial()
  !$       endif
  !$    endif
  !$ else

     call recv_serial()

  !$ endif

contains

  subroutine recv_serial()
    implicit none (external, type)
    do j = 1, nrecvs_m
       call MPI_Waitany(nrecvs_m, ireqr_m(:,icurr_m), jrecv, status)
       call MPI_Get_count(status, MPI_BYTE, nsize)

       call unpack_buf(jrecv, ipos)

       ! Check that recvs matched all of the sends!
       if (ipos /= nsize) write(*,'(1x,A,I0,1x,I0)') &
            "Error in mpi_recv_m: recv size does not match send ", ipos, nsize

       call MPI_Irecv(recv_m(jrecv)%buff, recv_m(jrecv)%nbytes, MPI_BYTE, &
                      recv_m(jrecv)%iremote, itag_m, MPI_COMM_OLAM,       &
                      ireqr_m(jrecv,inext_m))
    enddo
  end subroutine recv_serial

  !$ subroutine recv_parallel()
  !$   implicit none (external, type)
  !$   ready(1,:) = .false.
  !$   posted(:)  = .false.
  !$   jtmp       = 0
  !$   n_posted   = 0
  !$
  !$   do while (jtmp < nrecvs_m .or. n_posted < nrecvs_m)
  !$      if (jtmp < nrecvs_m) then
  !$         call MPI_Testsome(nrecvs_m, ireqr_m(:,icurr_m), ncomp, indices, statuses)
  !$         if (ncomp > 0) then
  !$            do k = 1, ncomp
  !$               jrecv = indices(k)
  !$               jtmp  = jtmp + 1
  !$               call MPI_Get_count(statuses(k), MPI_BYTE, nsize)
  !$
  !$omp            task firstprivate(jrecv,nsize) private(ipos) shared(ready)
  !$                  call unpack_buf(jrecv, ipos)
  !$                  if (ipos /= nsize) write(*,'(1x,A,I0,1x,I0)') &
  !$                       "Error in mpi_recv_m: recv size does not match send ", ipos, nsize
  !$omp               atomic write release
  !$                  ready(1,jrecv) = .true.
  !$omp            end task
  !$            enddo
  !$         endif
  !$      endif
  !$
  !$      if (n_posted < jtmp) then
  !$         do j = 1, nrecvs_m
  !$            if (posted(j)) cycle
  !$omp         atomic read acquire
  !$            is_ready = ready(1,j)
  !$            if (.not. is_ready) cycle
  !$            posted(j) = .true.
  !$            n_posted  = n_posted + 1
  !$            call MPI_Irecv(recv_m(j)%buff, recv_m(j)%nbytes, MPI_BYTE, &
  !$                           recv_m(j)%iremote, itag_m, MPI_COMM_OLAM,    &
  !$                           ireqr_m(j,inext_m))
  !$         enddo
  !$      endif
  !$omp   taskyield
  !$   enddo
  !$ end subroutine recv_parallel

  subroutine unpack_buf(jr, ipos)
    implicit none (external, type)
    integer, intent(in)  :: jr
    integer, intent(out) :: ipos

    ipos = 0
    if (present(rvara1))   call OLAM_Unpack(recv_m(jr), ipos, rvara1)
    if (present(rvara2))   call OLAM_Unpack(recv_m(jr), ipos, rvara2)
    if (present(r1dvara1)) call OLAM_Unpack(recv_m(jr), ipos, r1dvara1)
    if (present(i1dvara1)) call OLAM_Unpack(recv_m(jr), ipos, i1dvara1)
  end subroutine unpack_buf

#endif

end subroutine mpi_recv_m

!=============================================================================

subroutine mpi_recv_w(rvara1,   rvara2,   rvara3,   rvara4,   rvara5,   &
                      rvara6,   rvara7,   rvara8,   rvara9,   rvara10,  &
                      r1dvara1, r1dvara2, r1dvara3, r1dvara4, r3dvara1, &
                      r3dvara2, dvara1,   dvara2,   d1dvara1, d1dvara2, &
                      ivara1,   ivara2,   i1dvara1, i1dvara2, i1dvara3, &
                      scalars   )

! Subroutine to perform a parallel MPI receive of a "W group" or "S group"
! of field variables

#ifdef OLAM_MPI
  use mpi_f08,   only: MPI_Status, MPI_Waitany, MPI_Testsome, MPI_BYTE, MPI_Irecv, &
                       MPI_Get_count
  use mem_para,  only: MPI_COMM_OLAM
  use misc_coms, only: nthreads
  !$ use omp_lib, only: omp_in_parallel
#endif

  use iso_fortran_env, only: r8=>real64
  use var_tables,      only: vtab_r, nvar_par, nptonv
  use mem_grid,        only: mza, mwa, lsw, nsw_max

  implicit none (external, type)

  real, optional, contiguous, intent(inout) :: rvara1 (:,:)
  real, optional, contiguous, intent(inout) :: rvara2 (:,:)
  real, optional, contiguous, intent(inout) :: rvara3 (:,:)
  real, optional, contiguous, intent(inout) :: rvara4 (:,:)
  real, optional, contiguous, intent(inout) :: rvara5 (:,:)
  real, optional, contiguous, intent(inout) :: rvara6 (:,:)
  real, optional, contiguous, intent(inout) :: rvara7 (:,:)
  real, optional, contiguous, intent(inout) :: rvara8 (:,:)
  real, optional, contiguous, intent(inout) :: rvara9 (:,:)
  real, optional, contiguous, intent(inout) :: rvara10(:,:)

  real, optional, contiguous, intent(inout) :: r1dvara1(:)
  real, optional, contiguous, intent(inout) :: r1dvara2(:)
  real, optional, contiguous, intent(inout) :: r1dvara3(:)
  real, optional, contiguous, intent(inout) :: r1dvara4(:)

  real, optional, contiguous, intent(inout) :: r3dvara1(:,:,:)
  real, optional, contiguous, intent(inout) :: r3dvara2(:,:,:)

  real(r8), optional, contiguous, intent(inout) :: dvara1(:,:)
  real(r8), optional, contiguous, intent(inout) :: dvara2(:,:)

  real(r8), optional, contiguous, intent(inout) :: d1dvara1(:)
  real(r8), optional, contiguous, intent(inout) :: d1dvara2(:)

  integer, optional, contiguous, intent(inout) :: ivara1(:,:)
  integer, optional, contiguous, intent(inout) :: ivara2(:,:)

  integer, optional, contiguous, intent(inout) :: i1dvara1(:)
  integer, optional, contiguous, intent(inout) :: i1dvara2(:)
  integer, optional, contiguous, intent(inout) :: i1dvara3(:)

  character(1), optional, intent(in) :: scalars

#ifdef OLAM_MPI

  integer          :: ipos, nsize, j, jrecv
  type(MPI_Status) :: status
  !$ integer       :: jtmp, n_posted, ncomp, k
  !$ integer       :: indices(nrecvs_w)
  !$ type(MPI_Status) :: statuses(nrecvs_w)
  !$ logical       :: ready(16,nrecvs_w), posted(nrecvs_w), is_ready

  if (nrecvs_w == 0) return

  !$ if (nthreads > 1) then
  !$    if (omp_in_parallel()) then
  !$omp    master
  !$       if (nrecvs_w > 1) then
  !$          call recv_parallel()
  !$       else
  !$          call recv_serial()
  !$       endif
  !$omp    end master
  !$omp    barrier
  !$    else
  !$       if (nrecvs_w > 1) then
  !$omp       parallel shared(ready)
  !$omp       master
  !$             call recv_parallel()
  !$omp       end master
  !$omp       end parallel
  !$       else
  !$          call recv_serial()
  !$       endif
  !$    endif
  !$ else

     call recv_serial()

  !$ endif

contains

  subroutine recv_serial()
    implicit none (external, type)
    do j = 1, nrecvs_w
       call MPI_Waitany(nrecvs_w, ireqr_w(:,icurr_w), jrecv, status)
       call MPI_Get_count(status, MPI_BYTE, nsize)

       call unpack_buf(jrecv, ipos)

       ! Check that recvs matched all of the sends!
       if (ipos /= nsize) write(*,'(1x,A,I0,1x,I0)') &
            "Error in mpi_recv_w: recv size does not match send ", ipos, nsize

       call MPI_Irecv(recv_w(jrecv)%buff, recv_w(jrecv)%nbytes, MPI_BYTE, &
                      recv_w(jrecv)%iremote, itag_w, MPI_COMM_OLAM,       &
                      ireqr_w(jrecv,inext_w))
    enddo
  end subroutine recv_serial

  !$ subroutine recv_parallel()
  !$   implicit none (external, type)
  !$   ready(1,:) = .false.
  !$   posted(:)  = .false.
  !$   jtmp       = 0
  !$   n_posted   = 0
  !$
  !$   do while (jtmp < nrecvs_w .or. n_posted < nrecvs_w)
  !$      if (jtmp < nrecvs_w) then
  !$         call MPI_Testsome(nrecvs_w, ireqr_w(:,icurr_w), ncomp, indices, statuses)
  !$         if (ncomp > 0) then
  !$            do k = 1, ncomp
  !$               jrecv = indices(k)
  !$               jtmp  = jtmp + 1
  !$               call MPI_Get_count(statuses(k), MPI_BYTE, nsize)
  !$
  !$omp            task firstprivate(jrecv,nsize) private(ipos) shared(ready)
  !$                  call unpack_buf(jrecv, ipos)
  !$                  if (ipos /= nsize) write(*,'(1x,A,I0,1x,I0)') &
  !$                       "Error in mpi_recv_w: recv size does not match send ", ipos, nsize
  !$omp               atomic write release
  !$                  ready(1,jrecv) = .true.
  !$omp            end task
  !$            enddo
  !$         endif
  !$      endif
  !$
  !$      if (n_posted < jtmp) then
  !$         do j = 1, nrecvs_w
  !$            if (posted(j)) cycle
  !$omp         atomic read acquire
  !$            is_ready = ready(1,j)
  !$            if (.not. is_ready) cycle
  !$            posted(j) = .true.
  !$            n_posted  = n_posted + 1
  !$            call MPI_Irecv(recv_w(j)%buff, recv_w(j)%nbytes, MPI_BYTE, &
  !$                           recv_w(j)%iremote, itag_w, MPI_COMM_OLAM,    &
  !$                           ireqr_w(j,inext_w))
  !$         enddo
  !$      endif
  !$omp   taskyield
  !$   enddo
  !$ end subroutine recv_parallel

  subroutine unpack_buf(jr, ipos)
    implicit none (external, type)
    integer, intent(in)  :: jr
    integer, intent(out) :: ipos
    integer :: i, ivar

    ipos = 0

    if (present(rvara1))   call OLAM_Unpack(recv_w(jr), ipos, rvara1)
    if (present(rvara2))   call OLAM_Unpack(recv_w(jr), ipos, rvara2)
    if (present(rvara3))   call OLAM_Unpack(recv_w(jr), ipos, rvara3)
    if (present(rvara4))   call OLAM_Unpack(recv_w(jr), ipos, rvara4)
    if (present(rvara5))   call OLAM_Unpack(recv_w(jr), ipos, rvara5)
    if (present(rvara6))   call OLAM_Unpack(recv_w(jr), ipos, rvara6)
    if (present(rvara7))   call OLAM_Unpack(recv_w(jr), ipos, rvara7)
    if (present(rvara8))   call OLAM_Unpack(recv_w(jr), ipos, rvara8)
    if (present(rvara9))   call OLAM_Unpack(recv_w(jr), ipos, rvara9)
    if (present(rvara10))  call OLAM_Unpack(recv_w(jr), ipos, rvara10)

    if (present(r1dvara1)) call OLAM_Unpack(recv_w(jr), ipos, r1dvara1)
    if (present(r1dvara2)) call OLAM_Unpack(recv_w(jr), ipos, r1dvara2)
    if (present(r1dvara3)) call OLAM_Unpack(recv_w(jr), ipos, r1dvara3)
    if (present(r1dvara4)) call OLAM_Unpack(recv_w(jr), ipos, r1dvara4)

    if (present(r3dvara1)) call OLAM_Unpack(recv_w(jr), ipos, r3dvara1)
    if (present(r3dvara2)) call OLAM_Unpack(recv_w(jr), ipos, r3dvara2)

    if (present(dvara1))   call OLAM_Unpack(recv_w(jr), ipos, dvara1)
    if (present(dvara2))   call OLAM_Unpack(recv_w(jr), ipos, dvara2)

    if (present(d1dvara1)) call OLAM_Unpack(recv_w(jr), ipos, d1dvara1)
    if (present(d1dvara2)) call OLAM_Unpack(recv_w(jr), ipos, d1dvara2)

    if (present(ivara1)) call OLAM_Unpack(recv_w(jr), ipos, ivara1)
    if (present(ivara2)) call OLAM_Unpack(recv_w(jr), ipos, ivara2)

    if (present(i1dvara1)) call OLAM_Unpack(recv_w(jr), ipos, i1dvara1)
    if (present(i1dvara2)) call OLAM_Unpack(recv_w(jr), ipos, i1dvara2)
    if (present(i1dvara3)) call OLAM_Unpack(recv_w(jr), ipos, i1dvara3)

    if (present(scalars)) then
       do i = 1, nvar_par
          ivar = nptonv(i)
          call OLAM_Unpack(recv_w(jr), ipos, vtab_r(ivar)%rvar2_p)
       enddo
    endif

  end subroutine unpack_buf

#endif

end subroutine mpi_recv_w

!=============================================================================

subroutine olam_mpi_atm_stop()

#ifdef OLAM_MPI
  use mpi_f08
#endif

  use mem_para,  only: olam_mpi_barrier
  use misc_coms, only: iparallel

  implicit none (external, type)

#ifdef OLAM_MPI

  integer :: jrecv, ii, jsend
  logical :: flags

  if (iparallel == 1) then

     ! First make sure all processes get here so that all sends are finished

     call olam_mpi_barrier()

     ! Cancel any pending communication

     do ii = 1, 2

        do jrecv = 1, nrecvs_v
           if (ireqr_v(jrecv,ii) /= MPI_REQUEST_NULL) then
              call MPI_Cancel(ireqr_v(jrecv,ii))
           endif
        enddo

        do jsend = 1, nsends_v
           if (ireqs_v(jsend,ii) /= MPI_REQUEST_NULL) then
              call MPI_Cancel(ireqs_v(jsend,ii))
           endif
        enddo

        do jrecv = 1, nrecvs_m
           if (ireqr_m(jrecv,ii) /= MPI_REQUEST_NULL) then
              call MPI_Cancel(ireqr_m(jrecv,ii))
           endif
        enddo

        do jsend = 1, nsends_m
           if (ireqs_m(jsend,ii) /= MPI_REQUEST_NULL) then
              call MPI_Cancel(ireqs_m(jsend,ii))
           endif
        enddo

        do jrecv = 1, nrecvs_w
           if (ireqr_w(jrecv,ii) /= MPI_REQUEST_NULL) then
              call MPI_Cancel(ireqr_w(jrecv,ii))
           endif
        enddo

        do jsend = 1, nsends_w
           if (ireqs_w(jsend,ii) /= MPI_REQUEST_NULL) then
              call MPI_Cancel(ireqs_w(jsend,ii))
           endif
        enddo

     enddo

     ! Test that all communication requests have been completed or cancelled

     call olam_mpi_barrier()

     call MPI_Testall(nrecvs_v, ireqr_v(:,1), flags, MPI_STATUSES_IGNORE)
     call MPI_Testall(nrecvs_v, ireqr_v(:,2), flags, MPI_STATUSES_IGNORE)

     call MPI_Testall(nsends_v, ireqs_v(:,1), flags, MPI_STATUSES_IGNORE)
     call MPI_Testall(nsends_v, ireqs_v(:,2), flags, MPI_STATUSES_IGNORE)

     call MPI_Testall(nrecvs_m, ireqr_m(:,1), flags, MPI_STATUSES_IGNORE)
     call MPI_Testall(nrecvs_m, ireqr_m(:,2), flags, MPI_STATUSES_IGNORE)

     call MPI_Testall(nsends_m, ireqs_m(:,1), flags, MPI_STATUSES_IGNORE)
     call MPI_Testall(nsends_m, ireqs_m(:,2), flags, MPI_STATUSES_IGNORE)

     call MPI_Testall(nrecvs_w, ireqr_w(:,1), flags, MPI_STATUSES_IGNORE)
     call MPI_Testall(nrecvs_w, ireqr_w(:,2), flags, MPI_STATUSES_IGNORE)

     call MPI_Testall(nsends_w, ireqs_w(:,1), flags, MPI_STATUSES_IGNORE)
     call MPI_Testall(nsends_w, ireqs_w(:,2), flags, MPI_STATUSES_IGNORE)

  endif

  ! Deallocate unused arrays

  if (allocated(send_v)) deallocate(send_v)
  if (allocated(recv_v)) deallocate(recv_v)

  if (allocated(send_m)) deallocate(send_m)
  if (allocated(recv_m)) deallocate(recv_m)

  if (allocated(send_w)) deallocate(send_w)
  if (allocated(recv_w)) deallocate(recv_w)

  if (allocated(ireqs_v)) deallocate(ireqs_v)
  if (allocated(ireqr_v)) deallocate(ireqr_v)

  if (allocated(ireqs_m)) deallocate(ireqs_m)
  if (allocated(ireqr_m)) deallocate(ireqr_m)

  if (allocated(ireqs_w)) deallocate(ireqs_w)
  if (allocated(ireqr_w)) deallocate(ireqr_w)

#endif

end subroutine olam_mpi_atm_stop

#ifdef OLAM_MPI
!==================================================================
!  ---- COMPUTE CONTIGUOUS INDEX RUNS ----

subroutine compute_runs(ipts, jend, nruns, run_start, run_len)
  import, none
  implicit none (external, type)
  integer,              intent(in)  :: jend
  integer,              intent(in)  :: ipts(jend)
  integer,              intent(out) :: nruns
  integer, allocatable, intent(out) :: run_start(:)
  integer, allocatable, intent(out) :: run_len  (:)
  integer :: i, nb, bl, ds

  if (jend <= 0) then
     nruns = 0
     return
  endif

  nb = 1
  do i = 1, jend - 1
     if (ipts(i+1) /= ipts(i) + 1) nb = nb + 1
  enddo

  nruns = nb
  allocate(run_start(nruns))
  allocate(run_len  (nruns))

  bl = 1
  ds = ipts(1)
  nb = 0
  do i = 1, jend - 1
     if (ipts(i+1) /= ipts(i) + 1) then
        nb = nb + 1
        run_start(nb) = ds
        run_len(nb)   = bl
        bl = 1
        ds = ipts(i+1)
     else
        bl = bl + 1
     endif
  enddo

  nb = nb + 1
  run_start(nb) = ds
  run_len  (nb) = bl
end subroutine compute_runs

!==================================================================
!  ---- PACK ROUTINES (Copy contiguous runs and update 'pos') ----

subroutine pack_int_1d(arr, b, pos)
  use iso_fortran_env, only: int32
  import,              only: nodebuffs, c_memcpy, c_loc, c_ptr, c_size_t
  implicit none (external, type)
  integer(int32),  target, contiguous, intent(in)    :: arr(:)
  type(nodebuffs), target,             intent(inout) :: b
  integer,                             intent(inout) :: pos
  integer,                             parameter     :: BYTES_INT = 4
  integer                                            :: r, nbytes
  type(c_ptr)                                        :: cptr
  do r = 1, b%nruns
     nbytes = b%run_len(r) * BYTES_INT
     cptr = c_memcpy(c_loc(b%buff(pos + 1)), c_loc(arr(b%run_start(r))), int(nbytes, c_size_t))
     pos  = pos + nbytes
  enddo
end subroutine pack_int_1d


subroutine pack_real_1d(arr, b, pos)
  use iso_fortran_env, only: real32
  import,              only: nodebuffs, c_memcpy, c_loc, c_ptr, c_size_t
  implicit none (external, type)
  real(real32),    target, contiguous, intent(in)    :: arr(:)
  type(nodebuffs), target,             intent(inout) :: b
  integer,                             intent(inout) :: pos
  integer,                             parameter     :: BYTES_REAL = 4
  integer                                            :: r, nbytes
  type(c_ptr)                                        :: cptr
  do r = 1, b%nruns
     nbytes = b%run_len(r) * BYTES_REAL
     cptr = c_memcpy(c_loc(b%buff(pos + 1)), c_loc(arr(b%run_start(r))), int(nbytes, c_size_t))
     pos  = pos + nbytes
  enddo
end subroutine pack_real_1d


subroutine pack_dble_1d(arr, b, pos)
  use iso_fortran_env, only: real64
  import,              only: nodebuffs, c_memcpy, c_loc, c_ptr, c_size_t
  implicit none (external, type)
  real(real64),    target, contiguous, intent(in)    :: arr(:)
  type(nodebuffs), target,             intent(inout) :: b
  integer,                             intent(inout) :: pos
  integer,                             parameter     :: BYTES_DBLE = 8
  integer                                            :: r, nbytes
  type(c_ptr)                                        :: cptr
  do r = 1, b%nruns
     nbytes = b%run_len(r) * BYTES_DBLE
     cptr = c_memcpy(c_loc(b%buff(pos + 1)), c_loc(arr(b%run_start(r))), int(nbytes, c_size_t))
     pos  = pos + nbytes
  enddo
end subroutine pack_dble_1d


subroutine pack_int_2d(arr, b, pos)
  use iso_fortran_env, only: int32
  import,              only: nodebuffs, c_memcpy, c_loc, c_ptr, c_size_t
  implicit none (external, type)
  integer(int32),  target, contiguous, intent(in)    :: arr(:,:)
  type(nodebuffs), target,             intent(inout) :: b
  integer,                             intent(inout) :: pos
  integer,                             parameter     :: BYTES_INT = 4
  integer                                            :: r, n1, nbytes
  type(c_ptr)                                        :: cptr
  n1 = size(arr, 1)
  if (n1 == 0) return
  do r = 1, b%nruns
     nbytes = n1 * b%run_len(r) * BYTES_INT
     cptr = c_memcpy(c_loc(b%buff(pos + 1)), c_loc(arr(1, b%run_start(r))), int(nbytes, c_size_t))
     pos  = pos + nbytes
  enddo
end subroutine pack_int_2d


subroutine pack_real_2d(arr, b, pos)
  use iso_fortran_env, only: real32
  import,              only: nodebuffs, c_memcpy, c_loc, c_ptr, c_size_t
  implicit none (external, type)
  real(real32),    target, contiguous, intent(in)    :: arr(:,:)
  type(nodebuffs), target,             intent(inout) :: b
  integer,                             intent(inout) :: pos
  integer,                             parameter     :: BYTES_REAL = 4
  integer                                            :: r, n1, nbytes
  type(c_ptr)                                        :: cptr
  n1 = size(arr, 1)
  if (n1 == 0) return
  do r = 1, b%nruns
     nbytes = n1 * b%run_len(r) * BYTES_REAL
     cptr = c_memcpy(c_loc(b%buff(pos + 1)), c_loc(arr(1, b%run_start(r))), int(nbytes, c_size_t))
     pos  = pos + nbytes
  enddo
end subroutine pack_real_2d


subroutine pack_dble_2d(arr, b, pos)
  use iso_fortran_env, only: real64
  import,              only: nodebuffs, c_memcpy, c_loc, c_ptr, c_size_t
  implicit none (external, type)
  real(real64),    target, contiguous, intent(in)    :: arr(:,:)
  type(nodebuffs), target,             intent(inout) :: b
  integer,                             intent(inout) :: pos
  integer,                             parameter     :: BYTES_DBLE = 8
  integer                                            :: r, n1, nbytes
  type(c_ptr)                                        :: cptr
  n1 = size(arr, 1)
  if (n1 == 0) return
  do r = 1, b%nruns
     nbytes = n1 * b%run_len(r) * BYTES_DBLE
     cptr = c_memcpy(c_loc(b%buff(pos + 1)), c_loc(arr(1, b%run_start(r))), int(nbytes, c_size_t))
     pos  = pos + nbytes
  enddo
end subroutine pack_dble_2d


subroutine pack_int_3d(arr, b, pos)
  use iso_fortran_env, only: int32
  import,              only: nodebuffs, c_memcpy, c_loc, c_ptr, c_size_t
  implicit none (external, type)
  integer(int32),  target, contiguous, intent(in)    :: arr(:,:,:)
  type(nodebuffs), target,             intent(inout) :: b
  integer,                             intent(inout) :: pos
  integer,                             parameter     :: BYTES_INT = 4
  integer                                            :: r, n1, nbytes
  type(c_ptr)                                        :: cptr
  n1 = size(arr, 1) * size(arr, 2)
  if (n1 == 0) return
  do r = 1, b%nruns
     nbytes = n1 * b%run_len(r) * BYTES_INT
     cptr = c_memcpy(c_loc(b%buff(pos + 1)), c_loc(arr(1, 1, b%run_start(r))), int(nbytes, c_size_t))
     pos  = pos + nbytes
  enddo
end subroutine pack_int_3d


subroutine pack_real_3d(arr, b, pos)
  use iso_fortran_env, only: real32
  import,              only: nodebuffs, c_memcpy, c_loc, c_ptr, c_size_t
  implicit none (external, type)
  real(real32),    target, contiguous, intent(in)    :: arr(:,:,:)
  type(nodebuffs), target,             intent(inout) :: b
  integer,                             intent(inout) :: pos
  integer,                             parameter     :: BYTES_REAL = 4
  integer                                            :: r, n1, nbytes
  type(c_ptr)                                        :: cptr
  n1 = size(arr, 1) * size(arr, 2)
  if (n1 == 0) return
  do r = 1, b%nruns
     nbytes = n1 * b%run_len(r) * BYTES_REAL
     cptr = c_memcpy(c_loc(b%buff(pos + 1)), c_loc(arr(1, 1, b%run_start(r))), int(nbytes, c_size_t))
     pos  = pos + nbytes
  enddo
end subroutine pack_real_3d


subroutine pack_dble_3d(arr, b, pos)
  use iso_fortran_env, only: real64
  import,              only: nodebuffs, c_memcpy, c_loc, c_ptr, c_size_t
  implicit none (external, type)
  real(real64),    target, contiguous, intent(in)    :: arr(:,:,:)
  type(nodebuffs), target,             intent(inout) :: b
  integer,                             intent(inout) :: pos
  integer,                             parameter     :: BYTES_DBLE = 8
  integer                                            :: r, n1, nbytes
  type(c_ptr)                                        :: cptr
  n1 = size(arr, 1) * size(arr, 2)
  if (n1 == 0) return
  do r = 1, b%nruns
     nbytes = n1 * b%run_len(r) * BYTES_DBLE
     cptr = c_memcpy(c_loc(b%buff(pos + 1)), c_loc(arr(1, 1, b%run_start(r))), int(nbytes, c_size_t))
     pos  = pos + nbytes
  enddo
end subroutine pack_dble_3d


subroutine pack_int_0d(val, b, pos)
  use iso_fortran_env, only: int32
  import,              only: nodebuffs, c_memcpy, c_loc, c_ptr, c_size_t
  implicit none (external, type)
  integer(int32),  target, intent(in)    :: val
  type(nodebuffs), target, intent(in)    :: b
  integer,                 intent(inout) :: pos
  integer(c_size_t),       parameter     :: BYTES_INT = 4_c_size_t
  type(c_ptr)                            :: cptr
  cptr = c_memcpy(c_loc(b%buff(pos + 1)), c_loc(val), BYTES_INT)
  pos  = pos + 4
end subroutine pack_int_0d


subroutine pack_real_0d(val, b, pos)
  use iso_fortran_env, only: real32
  import,              only: nodebuffs, c_memcpy, c_loc, c_ptr, c_size_t
  implicit none (external, type)
  real(real32),    target, intent(in)    :: val
  type(nodebuffs), target, intent(in)    :: b
  integer,                 intent(inout) :: pos
  integer(c_size_t),       parameter     :: BYTES_REAL = 4_c_size_t
  type(c_ptr)                            :: cptr
  cptr = c_memcpy(c_loc(b%buff(pos + 1)), c_loc(val), BYTES_REAL)
  pos  = pos + 4
end subroutine pack_real_0d


subroutine pack_dble_0d(val, b, pos)
  use iso_fortran_env, only: real64
  import,              only: nodebuffs, c_memcpy, c_loc, c_ptr, c_size_t
  implicit none (external, type)
  real(real64),    target, intent(in)    :: val
  type(nodebuffs), target, intent(in)    :: b
  integer,                 intent(inout) :: pos
  integer(c_size_t),       parameter     :: BYTES_DBLE = 8_c_size_t
  type(c_ptr)                            :: cptr
  cptr = c_memcpy(c_loc(b%buff(pos + 1)), c_loc(val), BYTES_DBLE)
  pos  = pos + 8
end subroutine pack_dble_0d

!==================================================================
!  ---- UNPACK ROUTINES (Copy contiguous runs and update 'pos') ----

subroutine unpack_int_1d(b, pos, arr)
  use iso_fortran_env, only: int32
  import,              only: nodebuffs, c_memcpy, c_loc, c_ptr, c_size_t
  implicit none (external, type)
  type(nodebuffs), target,             intent(in)    :: b
  integer,                             intent(inout) :: pos
  integer(int32),  target, contiguous, intent(inout) :: arr(:)
  integer,                             parameter     :: BYTES_INT = 4
  integer                                            :: r, nbytes
  type(c_ptr)                                        :: cptr
  do r = 1, b%nruns
     nbytes = b%run_len(r) * BYTES_INT
     cptr = c_memcpy(c_loc(arr(b%run_start(r))), c_loc(b%buff(pos + 1)), int(nbytes, c_size_t))
     pos  = pos + nbytes
  enddo
end subroutine unpack_int_1d


subroutine unpack_real_1d(b, pos, arr)
  use iso_fortran_env, only: real32
  import,              only: nodebuffs, c_memcpy, c_loc, c_ptr, c_size_t
  implicit none (external, type)
  type(nodebuffs), target,             intent(in)    :: b
  integer,                             intent(inout) :: pos
  real(real32),    target, contiguous, intent(inout) :: arr(:)
  integer,                             parameter     :: BYTES_REAL = 4
  integer                                            :: r, nbytes
  type(c_ptr)                                        :: cptr
  do r = 1, b%nruns
     nbytes = b%run_len(r) * BYTES_REAL
     cptr = c_memcpy(c_loc(arr(b%run_start(r))), c_loc(b%buff(pos + 1)), int(nbytes, c_size_t))
     pos  = pos + nbytes
  enddo
end subroutine unpack_real_1d


subroutine unpack_dble_1d(b, pos, arr)
  use iso_fortran_env, only: real64
  import,              only: nodebuffs, c_memcpy, c_loc, c_ptr, c_size_t
  implicit none (external, type)
  type(nodebuffs), target,             intent(in)    :: b
  integer,                             intent(inout) :: pos
  real(real64),    target, contiguous, intent(inout) :: arr(:)
  integer,                             parameter     :: BYTES_DBLE = 8
  integer                                            :: r, nbytes
  type(c_ptr)                                        :: cptr
  do r = 1, b%nruns
     nbytes = b%run_len(r) * BYTES_DBLE
     cptr = c_memcpy(c_loc(arr(b%run_start(r))), c_loc(b%buff(pos + 1)), int(nbytes, c_size_t))
     pos  = pos + nbytes
  enddo
end subroutine unpack_dble_1d


subroutine unpack_int_2d(b, pos, arr)
  use iso_fortran_env, only: int32
  import,              only: nodebuffs, c_memcpy, c_loc, c_ptr, c_size_t
  implicit none (external, type)
  type(nodebuffs), target,             intent(in)    :: b
  integer,                             intent(inout) :: pos
  integer(int32),  target, contiguous, intent(inout) :: arr(:,:)
  integer,                             parameter     :: BYTES_INT = 4
  integer                                            :: r, n1, nbytes
  type(c_ptr)                                        :: cptr
  n1 = size(arr, 1)
  if (n1 == 0) return
  do r = 1, b%nruns
     nbytes = n1 * b%run_len(r) * BYTES_INT
     cptr = c_memcpy(c_loc(arr(1, b%run_start(r))), c_loc(b%buff(pos + 1)), int(nbytes, c_size_t))
     pos  = pos + nbytes
  enddo
end subroutine unpack_int_2d


subroutine unpack_real_2d(b, pos, arr)
  use iso_fortran_env, only: real32
  import,              only: nodebuffs, c_memcpy, c_loc, c_ptr, c_size_t
  implicit none (external, type)
  type(nodebuffs), target,             intent(in)    :: b
  integer,                             intent(inout) :: pos
  real(real32),    target, contiguous, intent(inout) :: arr(:,:)
  integer,                             parameter     :: BYTES_REAL = 4
  integer                                            :: r, n1, nbytes
  type(c_ptr)                                        :: cptr
  n1 = size(arr, 1)
  if (n1 == 0) return
  do r = 1, b%nruns
     nbytes = n1 * b%run_len(r) * BYTES_REAL
     cptr = c_memcpy(c_loc(arr(1, b%run_start(r))), c_loc(b%buff(pos + 1)), int(nbytes, c_size_t))
     pos  = pos + nbytes
  enddo
end subroutine unpack_real_2d


subroutine unpack_dble_2d(b, pos, arr)
  use iso_fortran_env, only: real64
  import,              only: nodebuffs, c_memcpy, c_loc, c_ptr, c_size_t
  implicit none (external, type)
  type(nodebuffs), target,             intent(in)    :: b
  integer,                             intent(inout) :: pos
  real(real64),    target, contiguous, intent(inout) :: arr(:,:)
  integer,                             parameter     :: BYTES_DBLE = 8
  integer                                            :: r, n1, nbytes
  type(c_ptr)                                        :: cptr
  n1 = size(arr, 1)
  if (n1 == 0) return
  do r = 1, b%nruns
     nbytes = n1 * b%run_len(r) * BYTES_DBLE
     cptr = c_memcpy(c_loc(arr(1, b%run_start(r))), c_loc(b%buff(pos + 1)), int(nbytes, c_size_t))
     pos  = pos + nbytes
  enddo
end subroutine unpack_dble_2d


subroutine unpack_int_3d(b, pos, arr)
  use iso_fortran_env, only: int32
  import,              only: nodebuffs, c_memcpy, c_loc, c_ptr, c_size_t
  implicit none (external, type)
  type(nodebuffs), target,             intent(in)    :: b
  integer,                             intent(inout) :: pos
  integer(int32),  target, contiguous, intent(inout) :: arr(:,:,:)
  integer,                             parameter     :: BYTES_INT = 4
  integer                                            :: r, n1, nbytes
  type(c_ptr)                                        :: cptr
  n1 = size(arr, 1) * size(arr, 2)
  if (n1 == 0) return
  do r = 1, b%nruns
     nbytes = n1 * b%run_len(r) * BYTES_INT
     cptr = c_memcpy(c_loc(arr(1, 1, b%run_start(r))), c_loc(b%buff(pos + 1)), int(nbytes, c_size_t))
     pos  = pos + nbytes
  enddo
end subroutine unpack_int_3d


subroutine unpack_real_3d(b, pos, arr)
  use iso_fortran_env, only: real32
  import,              only: nodebuffs, c_memcpy, c_loc, c_ptr, c_size_t
  implicit none (external, type)
  type(nodebuffs), target,             intent(in)    :: b
  integer,                             intent(inout) :: pos
  real(real32),    target, contiguous, intent(inout) :: arr(:,:,:)
  integer,                             parameter     :: BYTES_REAL = 4
  integer                                            :: r, n1, nbytes
  type(c_ptr)                                        :: cptr
  n1 = size(arr, 1) * size(arr, 2)
  if (n1 == 0) return
  do r = 1, b%nruns
     nbytes = n1 * b%run_len(r) * BYTES_REAL
     cptr = c_memcpy(c_loc(arr(1, 1, b%run_start(r))), c_loc(b%buff(pos + 1)), int(nbytes, c_size_t))
     pos  = pos + nbytes
  enddo
end subroutine unpack_real_3d


subroutine unpack_dble_3d(b, pos, arr)
  use iso_fortran_env, only: real64
  import,              only: nodebuffs, c_memcpy, c_loc, c_ptr, c_size_t
  implicit none (external, type)
  type(nodebuffs), target,             intent(in)    :: b
  integer,                             intent(inout) :: pos
  real(real64),    target, contiguous, intent(inout) :: arr(:,:,:)
  integer,                             parameter     :: BYTES_DBLE = 8
  integer                                            :: r, n1, nbytes
  type(c_ptr)                                        :: cptr
  n1 = size(arr, 1) * size(arr, 2)
  if (n1 == 0) return
  do r = 1, b%nruns
     nbytes = n1 * b%run_len(r) * BYTES_DBLE
     cptr = c_memcpy(c_loc(arr(1, 1, b%run_start(r))), c_loc(b%buff(pos + 1)), int(nbytes, c_size_t))
     pos  = pos + nbytes
  enddo
end subroutine unpack_dble_3d


subroutine unpack_int_0d(b, pos, val)
  use iso_fortran_env, only: int32
  import,              only: nodebuffs, c_memcpy, c_loc, c_ptr, c_size_t
  implicit none (external, type)
  type(nodebuffs),  target, intent(in)    :: b
  integer,                  intent(inout) :: pos
  integer(int32),   target, intent(inout) :: val
  integer(c_size_t),        parameter     :: BYTES_INT = 4_c_size_t
  type(c_ptr)                             :: cptr
  cptr = c_memcpy(c_loc(val), c_loc(b%buff(pos + 1)), BYTES_INT)
  pos  = pos + 4
end subroutine unpack_int_0d


subroutine unpack_real_0d(b, pos, val)
  use iso_fortran_env, only: real32
  import,              only: nodebuffs, c_memcpy, c_loc, c_ptr, c_size_t
  implicit none (external, type)
  type(nodebuffs), target, intent(in)    :: b
  integer,                 intent(inout) :: pos
  real(real32),    target, intent(inout) :: val
  integer(c_size_t),       parameter     :: BYTES_REAL = 4_c_size_t
  type(c_ptr)                            :: cptr
  cptr = c_memcpy(c_loc(val), c_loc(b%buff(pos + 1)), BYTES_REAL)
  pos  = pos + 4
end subroutine unpack_real_0d


subroutine unpack_dble_0d(b, pos, val)
  use iso_fortran_env, only: real64
  import,              only: nodebuffs, c_memcpy, c_loc, c_ptr, c_size_t
  implicit none (external, type)
  type(nodebuffs), target, intent(in)    :: b
  integer,                 intent(inout) :: pos
  real(real64),    target, intent(inout) :: val
  integer(c_size_t),       parameter     :: BYTES_DBLE = 8_c_size_t
  type(c_ptr)                            :: cptr
  cptr = c_memcpy(c_loc(val), c_loc(b%buff(pos + 1)), BYTES_DBLE)
  pos  = pos + 8
end subroutine unpack_dble_0d

!==================================================================
#endif

End Module olam_mpi_atm
