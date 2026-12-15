#if _OPENMP >= 202011
#define master masked
#endif

Module olam_mpi_sfc

  use iso_fortran_env, only: i1 => int8

#ifdef OLAM_MPI
  use mpi_f08,       only: MPI_Request
  use iso_c_binding, only: c_ptr, c_size_t, c_loc
#endif

  implicit none (external, type)
  private

  integer, parameter :: itag_wsfc = 11
  integer, parameter :: itag_vsfc = 12
  integer, parameter :: itag_msfc = 13

  integer, public :: nsends_wsfc, nrecvs_wsfc
  integer, public :: nsends_vsfc, nrecvs_vsfc
  integer, public :: nsends_msfc, nrecvs_msfc

  Type nodebuffs
     integer(i1), pointer, contiguous :: buff(:)
     integer,     allocatable         :: ipts(:)
     integer,     allocatable         :: run_start(:)
     integer,     allocatable         :: run_len(:)
     integer                          :: nruns   =  0
     integer                          :: nbytes  =  0
     integer                          :: jend    =  0
     integer                          :: iremote = -1
  End Type nodebuffs

  type(nodebuffs), public, allocatable :: send_wsfc(:), recv_wsfc(:)
  type(nodebuffs), public, allocatable :: send_vsfc(:), recv_vsfc(:)
  type(nodebuffs), public, allocatable :: send_msfc(:), recv_msfc(:)

  type(nodebuffs),         allocatable :: send_wland(:), recv_wland(:)
  type(nodebuffs),         allocatable :: send_wlake(:), recv_wlake(:)
  type(nodebuffs),         allocatable :: send_wsea (:), recv_wsea (:)
  type(nodebuffs),         allocatable :: send_wswm (:), recv_wswm (:)

  type(nodebuffs),         allocatable :: send_vswm (:), recv_vswm (:)

#ifdef OLAM_MPI

  integer                        :: icurr_wsfc = 1
  integer                        :: inext_wsfc = 2
  type(MPI_Request), allocatable :: ireqr_wsfc(:,:)
  type(MPI_Request), allocatable :: ireqs_wsfc(:,:)

  integer                        :: icurr_vsfc = 1
  integer                        :: inext_vsfc = 2
  type(MPI_Request), allocatable :: ireqr_vsfc(:,:)
  type(MPI_Request), allocatable :: ireqs_vsfc(:,:)

  integer                        :: icurr_msfc = 1
  integer                        :: inext_msfc = 2
  type(MPI_Request), allocatable :: ireqr_msfc(:,:)
  type(MPI_Request), allocatable :: ireqs_msfc(:,:)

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

  public :: olam_mpi_sfc_start, olam_mpi_sfc_stop, &
            mpi_send_wsfc,      mpi_recv_wsfc,     &
            mpi_send_msfc,      mpi_recv_msfc,     &
            mpi_send_vsfc,      mpi_recv_vsfc

Contains

subroutine olam_mpi_sfc_start()

#ifdef OLAM_MPI
  use mem_para,    only: nbytes_int, nbytes_real
  use mem_land,    only: nzg, nzs_max
  use umwm_module, only: om, pm, umwmflg
  use mpi_f08,     only: MPI_REQUEST_NULL, MPI_Irecv, MPI_BYTE
  use mem_para,    only: MPI_COMM_OLAM
  use mem_land,    only: omland, mland
  use mem_lake,    only: omlake, mlake
  use mem_sea,     only: omsea
  use mem_sfcg,    only: sfcg, itab_vsfc, nswmzons
#endif

  implicit none (external, type)

#ifdef OLAM_MPI
  integer :: jrecv, jsend, j
  integer :: nbytes_per_iwsfc
  integer :: nbytes_per_ivsfc
  integer :: nbytes_per_imsfc
  integer :: nland, nlake, nsea, nswm
  integer :: iwsfc, iland, ilake, isea
  integer :: ivsfc, iw1, iw2

  allocate( ireqs_wsfc(nsends_wsfc,2) ) ; ireqs_wsfc = MPI_REQUEST_NULL
  allocate( ireqr_wsfc(nrecvs_wsfc,2) ) ; ireqr_wsfc = MPI_REQUEST_NULL

  allocate( ireqs_vsfc(nsends_vsfc,2) ) ; ireqs_vsfc = MPI_REQUEST_NULL
  allocate( ireqr_vsfc(nrecvs_vsfc,2) ) ; ireqr_vsfc = MPI_REQUEST_NULL

  allocate( ireqs_msfc(nsends_msfc,2) ) ; ireqs_msfc = MPI_REQUEST_NULL
  allocate( ireqr_msfc(nrecvs_msfc,2) ) ; ireqr_msfc = MPI_REQUEST_NULL

  ! Determine max number of bytes to send per IWSFC column

  if (umwmflg == 1) then

     nbytes_per_iwsfc = 3                                  * nbytes_int  &
                      + max(24 + 2*nzg + 3*nzs_max, om*pm) * nbytes_real
  else

     nbytes_per_iwsfc =  3           * nbytes_int  &
                      + 24           * nbytes_real &
                      +  2 * nzg     * nbytes_real &
                      +  3 * nzs_max * nbytes_real
  endif

  do jrecv = 1, nrecvs_wsfc
     recv_wsfc(jrecv)%nbytes  = recv_wsfc(jrecv)%jend * nbytes_per_iwsfc
     allocate( recv_wsfc(jrecv)%buff( recv_wsfc(jrecv)%nbytes ) )
     call compute_runs(recv_wsfc(jrecv)%ipts, recv_wsfc(jrecv)%jend, &
                       recv_wsfc(jrecv)%nruns, recv_wsfc(jrecv)%run_start, recv_wsfc(jrecv)%run_len)
  enddo

  do jsend = 1, nsends_wsfc
     send_wsfc(jsend)%nbytes  = send_wsfc(jsend)%jend * nbytes_per_iwsfc
     allocate( send_wsfc(jsend)%buff( send_wsfc(jsend)%nbytes ) )
     call compute_runs(send_wsfc(jsend)%ipts, send_wsfc(jsend)%jend, &
                       send_wsfc(jsend)%nruns, send_wsfc(jsend)%run_start, send_wsfc(jsend)%run_len)
  enddo

  ! Determine number of bytes to send per IVSFC column

  nbytes_per_ivsfc = 8       * nbytes_real &
                   + 2 * nzg * nbytes_real

  do jrecv = 1, nrecvs_vsfc
     recv_vsfc(jrecv)%nbytes  = recv_vsfc(jrecv)%jend * nbytes_per_ivsfc
     allocate( recv_vsfc(jrecv)%buff( recv_vsfc(jrecv)%nbytes ) )
     call compute_runs(recv_vsfc(jrecv)%ipts, recv_vsfc(jrecv)%jend, &
                       recv_vsfc(jrecv)%nruns, recv_vsfc(jrecv)%run_start, recv_vsfc(jrecv)%run_len)
  enddo

  do jsend = 1, nsends_vsfc
     send_vsfc(jsend)%nbytes  = send_vsfc(jsend)%jend * nbytes_per_ivsfc
     allocate( send_vsfc(jsend)%buff( send_vsfc(jsend)%nbytes ) )
     call compute_runs(send_vsfc(jsend)%ipts, send_vsfc(jsend)%jend, &
                       send_vsfc(jsend)%nruns, send_vsfc(jsend)%run_start, send_vsfc(jsend)%run_len)
  enddo

  ! Determine number of bytes to send per IMSFC column

  nbytes_per_imsfc = 1 * nbytes_real

  do jrecv = 1, nrecvs_msfc
     recv_msfc(jrecv)%nbytes  = recv_msfc(jrecv)%jend * nbytes_per_imsfc
     allocate( recv_msfc(jrecv)%buff( recv_msfc(jrecv)%nbytes ) )
     call compute_runs(recv_msfc(jrecv)%ipts, recv_msfc(jrecv)%jend, &
                       recv_msfc(jrecv)%nruns, recv_msfc(jrecv)%run_start, recv_msfc(jrecv)%run_len)
  enddo

  do jsend = 1, nsends_msfc
     send_msfc(jsend)%nbytes = send_msfc(jsend)%jend * nbytes_per_imsfc
     allocate( send_msfc(jsend)%buff( send_msfc(jsend)%nbytes ) )
     call compute_runs(send_msfc(jsend)%ipts, send_msfc(jsend)%jend, &
                       send_msfc(jsend)%nruns, send_msfc(jsend)%run_start, send_msfc(jsend)%run_len)
  enddo

  ! Pre-post non-blocking receives

  do jrecv = 1, nrecvs_wsfc
     call MPI_Irecv(recv_wsfc(jrecv)%buff, recv_wsfc(jrecv)%nbytes, MPI_BYTE, &
                    recv_wsfc(jrecv)%iremote, itag_wsfc, MPI_COMM_OLAM,       &
                    ireqr_wsfc(jrecv,inext_wsfc)                              )
  enddo

  do jrecv = 1, nrecvs_vsfc
     call MPI_Irecv(recv_vsfc(jrecv)%buff, recv_vsfc(jrecv)%nbytes, MPI_BYTE, &
                    recv_vsfc(jrecv)%iremote, itag_vsfc, MPI_COMM_OLAM,       &
                    ireqr_vsfc(jrecv,inext_vsfc)                              )
  enddo

  do jrecv = 1, nrecvs_msfc
     call MPI_Irecv(recv_msfc(jrecv)%buff, recv_msfc(jrecv)%nbytes, MPI_BYTE, &
                    recv_msfc(jrecv)%iremote, itag_msfc, MPI_COMM_OLAM,       &
                    ireqr_msfc(jrecv,inext_msfc)                              )
  enddo

  ! land/lake/sea/swm WSEND buffers

  allocate(send_wland(nsends_wsfc))
  allocate(send_wlake(nsends_wsfc))
  allocate(send_wsea (nsends_wsfc))
  allocate(send_wswm (nsends_wsfc))

  do jsend = 1, nsends_wsfc

     send_wland(jsend)%buff => send_wsfc(jsend)%buff
     send_wlake(jsend)%buff => send_wsfc(jsend)%buff
     send_wsea (jsend)%buff => send_wsfc(jsend)%buff
     send_wswm (jsend)%buff => send_wsfc(jsend)%buff

     send_wland(jsend)%nbytes = send_wsfc(jsend)%nbytes
     send_wlake(jsend)%nbytes = send_wsfc(jsend)%nbytes
     send_wsea (jsend)%nbytes = send_wsfc(jsend)%nbytes
     send_wswm (jsend)%nbytes = send_wsfc(jsend)%nbytes

     send_wland(jsend)%iremote = send_wsfc(jsend)%iremote
     send_wlake(jsend)%iremote = send_wsfc(jsend)%iremote
     send_wsea (jsend)%iremote = send_wsfc(jsend)%iremote
     send_wswm (jsend)%iremote = send_wsfc(jsend)%iremote

     nland = 0
     nlake = 0
     nsea  = 0
     nswm  = 0

     do j = 1, send_wsfc(jsend)%jend
        iwsfc = send_wsfc(jsend)%ipts(j)
        if (iwsfc <= mland) then
           nland = nland + 1
        elseif (iwsfc <= mland+mlake-1) then
           nlake = nlake + 1
        else
           nsea = nsea + 1
           if (sfcg%swm_active(iwsfc)) nswm = nswm + 1
        endif
     enddo

     send_wland(jsend)%jend = nland
     send_wlake(jsend)%jend = nlake
     send_wsea (jsend)%jend = nsea
     send_wswm (jsend)%jend = nswm

     allocate( send_wland(jsend)%ipts( nland ) )
     allocate( send_wlake(jsend)%ipts( nlake ) )
     allocate( send_wsea (jsend)%ipts( nsea  ) )
     allocate( send_wswm (jsend)%ipts( nswm  ) )

     nland = 0
     nlake = 0
     nsea  = 0
     nswm  = 0

     do j = 1, send_wsfc(jsend)%jend
        iwsfc = send_wsfc(jsend)%ipts(j)
        if (iwsfc <= mland) then
           nland = nland + 1
           iland = iwsfc - omland
           send_wland(jsend)%ipts( nland ) = iland
        elseif (iwsfc <= mland+mlake-1) then
           nlake = nlake + 1
           ilake = iwsfc - omlake
           send_wlake(jsend)%ipts( nlake ) = ilake
        else
           nsea = nsea + 1
           isea = iwsfc - omsea
           send_wsea(jsend)%ipts( nsea ) = isea
           if (sfcg%swm_active(iwsfc)) then
              nswm = nswm + 1
              send_wswm(jsend)%ipts( nswm ) = isea
           endif
        endif
     enddo

     call compute_runs(send_wland(jsend)%ipts, send_wland(jsend)%jend, &
                       send_wland(jsend)%nruns, send_wland(jsend)%run_start, send_wland(jsend)%run_len)
     call compute_runs(send_wlake(jsend)%ipts, send_wlake(jsend)%jend, &
                       send_wlake(jsend)%nruns, send_wlake(jsend)%run_start, send_wlake(jsend)%run_len)
     call compute_runs(send_wsea(jsend)%ipts, send_wsea(jsend)%jend, &
                       send_wsea(jsend)%nruns, send_wsea(jsend)%run_start, send_wsea(jsend)%run_len)
     call compute_runs(send_wswm(jsend)%ipts, send_wswm(jsend)%jend, &
                       send_wswm(jsend)%nruns, send_wswm(jsend)%run_start, send_wswm(jsend)%run_len)

  enddo  ! jsend

  ! land/lake/sea/swm WRECV buffers

  allocate(recv_wland(nrecvs_wsfc))
  allocate(recv_wlake(nrecvs_wsfc))
  allocate(recv_wsea (nrecvs_wsfc))
  allocate(recv_wswm (nrecvs_wsfc))

  do jrecv = 1, nrecvs_wsfc

     recv_wland(jrecv)%buff => recv_wsfc(jrecv)%buff
     recv_wlake(jrecv)%buff => recv_wsfc(jrecv)%buff
     recv_wsea (jrecv)%buff => recv_wsfc(jrecv)%buff
     recv_wswm (jrecv)%buff => recv_wsfc(jrecv)%buff

     recv_wland(jrecv)%nbytes = recv_wsfc(jrecv)%nbytes
     recv_wlake(jrecv)%nbytes = recv_wsfc(jrecv)%nbytes
     recv_wsea (jrecv)%nbytes = recv_wsfc(jrecv)%nbytes
     recv_wswm (jrecv)%nbytes = recv_wsfc(jrecv)%nbytes

     recv_wland(jrecv)%iremote = recv_wsfc(jrecv)%iremote
     recv_wlake(jrecv)%iremote = recv_wsfc(jrecv)%iremote
     recv_wsea (jrecv)%iremote = recv_wsfc(jrecv)%iremote
     recv_wswm (jrecv)%iremote = recv_wsfc(jrecv)%iremote

     nland = 0
     nlake = 0
     nsea  = 0
     nswm  = 0

     do j = 1, recv_wsfc(jrecv)%jend
        iwsfc = recv_wsfc(jrecv)%ipts(j)
        if (iwsfc <= mland) then
           nland = nland + 1
        elseif (iwsfc <= mland+mlake-1) then
           nlake = nlake + 1
        else
           nsea = nsea + 1
           if (sfcg%swm_active(iwsfc)) nswm = nswm + 1
        endif
     enddo

     recv_wland(jrecv)%jend = nland
     recv_wlake(jrecv)%jend = nlake
     recv_wsea (jrecv)%jend = nsea
     recv_wswm (jrecv)%jend = nswm

     allocate( recv_wland(jrecv)%ipts( nland ) )
     allocate( recv_wlake(jrecv)%ipts( nlake ) )
     allocate( recv_wsea (jrecv)%ipts( nsea  ) )
     allocate( recv_wswm (jrecv)%ipts( nswm  ) )

     nland = 0
     nlake = 0
     nsea  = 0
     nswm  = 0

     do j = 1, recv_wsfc(jrecv)%jend
        iwsfc = recv_wsfc(jrecv)%ipts(j)
        if (iwsfc <= mland) then
           nland = nland + 1
           iland = iwsfc - omland
           recv_wland(jrecv)%ipts( nland ) = iland
        elseif (iwsfc <= mland+mlake-1) then
           nlake = nlake + 1
           ilake = iwsfc - omlake
           recv_wlake(jrecv)%ipts( nlake ) = ilake
        else
           nsea = nsea + 1
           isea = iwsfc - omsea
           recv_wsea(jrecv)%ipts( nsea ) = isea
           if (sfcg%swm_active(iwsfc)) then
              nswm = nswm + 1
              recv_wswm(jrecv)%ipts( nswm ) = isea
           endif
        endif
     enddo

     call compute_runs(recv_wland(jrecv)%ipts, recv_wland(jrecv)%jend, &
                       recv_wland(jrecv)%nruns, recv_wland(jrecv)%run_start, recv_wland(jrecv)%run_len)
     call compute_runs(recv_wlake(jrecv)%ipts, recv_wlake(jrecv)%jend, &
                       recv_wlake(jrecv)%nruns, recv_wlake(jrecv)%run_start, recv_wlake(jrecv)%run_len)
     call compute_runs(recv_wsea(jrecv)%ipts, recv_wsea(jrecv)%jend, &
                       recv_wsea(jrecv)%nruns, recv_wsea(jrecv)%run_start, recv_wsea(jrecv)%run_len)
     call compute_runs(recv_wswm(jrecv)%ipts, recv_wswm(jrecv)%jend, &
                       recv_wswm(jrecv)%nruns, recv_wswm(jrecv)%run_start, recv_wswm(jrecv)%run_len)

  enddo  ! jrecv

  ! land/lake/sea/swm VSEND buffers

  allocate(send_vswm (nsends_vsfc))

  do jsend = 1, nsends_vsfc

     send_vswm(jsend)%buff   => send_vsfc(jsend)%buff
     send_vswm(jsend)%nbytes  = send_vsfc(jsend)%nbytes
     send_vswm(jsend)%iremote = send_vsfc(jsend)%iremote

     nswm  = 0

     if (nswmzons > 0) then
        do j = 1, send_vsfc(jsend)%jend
           ivsfc = send_vsfc(jsend)%ipts(j)
           iw1   = itab_vsfc(ivsfc)%iwn(1)
           iw2   = itab_vsfc(ivsfc)%iwn(2)
           if (sfcg%swm_active(iw1) .and. sfcg%swm_active(iw2)) then
              nswm = nswm + 1
           endif
        enddo
     endif

     send_vswm (jsend)%jend = nswm
     allocate( send_vswm (jsend)%ipts( nswm ) )

     nswm  = 0

     if (nswmzons > 0) then
        do j = 1, send_vsfc(jsend)%jend
           ivsfc = send_vsfc(jsend)%ipts(j)
           iw1   = itab_vsfc(ivsfc)%iwn(1)
           iw2   = itab_vsfc(ivsfc)%iwn(2)
           if (sfcg%swm_active(iw1) .and. sfcg%swm_active(iw2)) then
              nswm = nswm + 1
              send_vswm(jsend)%ipts( nswm ) = ivsfc
           endif
        enddo
     endif

     call compute_runs(send_vswm(jsend)%ipts, send_vswm(jsend)%jend, &
                       send_vswm(jsend)%nruns, send_vswm(jsend)%run_start, send_vswm(jsend)%run_len)

  enddo  ! jsend

  ! land/lake/sea/swm VRECV buffers

  allocate(recv_vswm (nrecvs_vsfc))

  do jrecv = 1, nrecvs_vsfc

     recv_vswm(jrecv)%buff   => recv_vsfc(jrecv)%buff
     recv_vswm(jrecv)%nbytes  = recv_vsfc(jrecv)%nbytes
     recv_vswm(jrecv)%iremote = recv_vsfc(jrecv)%iremote

     nswm  = 0

     if (nswmzons > 0) then
        do j = 1, recv_vsfc(jrecv)%jend
           ivsfc = recv_vsfc(jrecv)%ipts(j)
           iw1   = itab_vsfc(ivsfc)%iwn(1)
           iw2   = itab_vsfc(ivsfc)%iwn(2)
           if (sfcg%swm_active(iw1) .and. sfcg%swm_active(iw2)) then
              nswm = nswm + 1
           endif
        enddo
     endif

     recv_vswm (jrecv)%jend = nswm
     allocate( recv_vswm (jrecv)%ipts( nswm ) )

     nswm  = 0

     if (nswmzons > 0) then
        do j = 1, recv_vsfc(jrecv)%jend
           ivsfc = recv_vsfc(jrecv)%ipts(j)
           iw1   = itab_vsfc(ivsfc)%iwn(1)
           iw2   = itab_vsfc(ivsfc)%iwn(2)
           if (sfcg%swm_active(iw1) .and. sfcg%swm_active(iw2)) then
              nswm = nswm + 1
              recv_vswm(jrecv)%ipts( nswm ) = ivsfc
           endif
        enddo
     endif

     call compute_runs(recv_vswm(jrecv)%ipts, recv_vswm(jrecv)%jend, &
                       recv_vswm(jrecv)%nruns, recv_vswm(jrecv)%run_start, recv_vswm(jrecv)%run_len)

  enddo  ! jrecv

#endif

end subroutine olam_mpi_sfc_start

!===============================================================================

subroutine mpi_send_wsfc(set, soil_watfrac, div2d_ex, umwmvar, rvar, ivar)

  ! Subroutine to perform a parallel MPI send of a "WSFC group"
  ! of field variables

#ifdef OLAM_MPI
  use mpi_f08,   only: MPI_Isend, MPI_Waitany, MPI_Testsome, MPI_BYTE, &
                       MPI_STATUS_IGNORE, MPI_STATUSES_IGNORE
  use mem_para,  only: MPI_COMM_OLAM
  use misc_coms, only: nthreads
  !$ use omp_lib, only: omp_in_parallel
#endif

  use mem_sfcg,    only: sfcg, mwsfc
  use mem_land,    only: nzg, nzs_max, land, mland, omland
  use mem_lake,    only: lake, omlake
  use mem_sea,     only: sea, msea, omsea
  use sea_coms,    only: nzi
  use misc_coms,   only: do_chem, io6
  use umwm_module, only: om, pm

  implicit none (external, type)

  character(*),      intent(in)    :: set
  real,    optional, intent(inout) :: soil_watfrac(nzg,mland)
  real,    optional, intent(inout) :: div2d_ex(msea)
  real,    optional, intent(inout) :: rvar(mwsfc)
  integer, optional, intent(inout) :: ivar(mwsfc)
  real,    optional, intent(inout) :: umwmvar(om,pm,msea)

#ifdef OLAM_MPI

  integer       :: ipos, iset, j, jsend
  logical, save :: firstime = .true.
  !$ integer    :: jtmp, n_posted, ncomp, k
  !$ integer    :: isize(16,nsends_wsfc), indices(nsends_wsfc)
  !$ logical    :: posted(nsends_wsfc)

  select case (set)
  case('head')
     iset = 1
  case('swm_grad')
     iset = 2
  case('swm_progw')
     iset = 3
  case('swm_div2d_ex')
     iset = 4
  case('swm_diagvel')
     iset = 5
  case('sfc_driv_end')
     iset = 6
  case('avgatm')
     iset = 7
  case('plot_avg')
     iset = 8
  case('umwm')
     iset = 9
  case default
     iset = 0
  end select

  if (iset == 0) then
     write(io6,*) "Illegal value of set in mpi_send_wsfc."
     write(io6,*) "Returning without sending data."
     return
  endif

  if (nsends_wsfc == 0) return

  !$ if (nthreads > 1) then
  !$    if (omp_in_parallel()) then
  !$omp    master
  !$       if (nsends_wsfc > 1) then
  !$          call send_parallel()
  !$       else
  !$          call send_serial()
  !$       endif
  !$       icurr_wsfc = mod(icurr_wsfc,2) + 1
  !$       inext_wsfc = mod(inext_wsfc,2) + 1
  !$       if (firstime) firstime = .false.
  !$omp    end master
  !$omp    barrier
  !$    else
  !$       if (nsends_wsfc > 1) then
  !$omp       parallel shared(isize)
  !$omp       master
  !$             call send_parallel()
  !$omp       end master
  !$omp       end parallel
  !$       else
  !$          call send_serial()
  !$       endif
  !$       icurr_wsfc = mod(icurr_wsfc,2) + 1
  !$       inext_wsfc = mod(inext_wsfc,2) + 1
  !$       if (firstime) firstime = .false.
  !$    endif
  !$ else

     call send_serial()

     icurr_wsfc = mod(icurr_wsfc,2) + 1
     inext_wsfc = mod(inext_wsfc,2) + 1

     if (firstime) firstime = .false.

  !$ endif

contains

  subroutine send_serial()
    implicit none (external, type)
    do j = 1, nsends_wsfc
       if (firstime) then
          jsend = j
       else
          ! Make sure previous send is finished
          call MPI_Waitany(nsends_wsfc, ireqs_wsfc(:,icurr_wsfc), jsend, MPI_STATUS_IGNORE)
       endif

       call pack_buf(jsend, ipos)

       call MPI_Isend(send_wsfc(jsend)%buff, ipos, MPI_BYTE, &
                      send_wsfc(jsend)%iremote, itag_wsfc, MPI_COMM_OLAM, &
                      ireqs_wsfc(jsend,inext_wsfc))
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
  !$      do jsend = 1, nsends_wsfc
  !$omp       task firstprivate(jsend) private(ipos) shared(isize)
  !$            call pack_buf(jsend, ipos)
  !$omp         atomic write release
  !$            isize(1,jsend) = ipos
  !$omp       end task
  !$      enddo
  !$      jtmp = nsends_wsfc
  !$   endif
  !$
  !$   do while (jtmp < nsends_wsfc .or. n_posted < nsends_wsfc)
  !$      if (jtmp < nsends_wsfc) then
  !$         call MPI_Testsome(nsends_wsfc, ireqs_wsfc(:,icurr_wsfc), ncomp, indices, MPI_STATUSES_IGNORE)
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
  !$         do j = 1, nsends_wsfc
  !$            if (posted(j)) cycle
  !$omp         atomic read acquire
  !$            ipos = isize(1,j)
  !$            if (ipos < 0) cycle
  !$            posted(j) = .true.
  !$            n_posted  = n_posted + 1
  !$            call MPI_Isend(send_wsfc(j)%buff, ipos, MPI_BYTE, &
  !$                           send_wsfc(j)%iremote, itag_wsfc, MPI_COMM_OLAM, &
  !$                           ireqs_wsfc(j,inext_wsfc))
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

    if (iset == 1) then  ! 'head'

       call OLAM_Pack(land%head,    send_wland(js), ipos)
       call OLAM_Pack(soil_watfrac, send_wland(js), ipos)

    elseif (iset == 2) then  ! 'swm_grad'

       call OLAM_Pack(sea%gxps_vxe, send_wswm(js), ipos)
       call OLAM_Pack(sea%gxps_vye, send_wswm(js), ipos)
       call OLAM_Pack(sea%gxps_vze, send_wswm(js), ipos)
       call OLAM_Pack(sea%gyps_vxe, send_wswm(js), ipos)
       call OLAM_Pack(sea%gyps_vye, send_wswm(js), ipos)
       call OLAM_Pack(sea%gyps_vze, send_wswm(js), ipos)

    elseif (iset == 3) then  ! 'swm_progw'

       call OLAM_Pack(sea%vmxet,      send_wswm(js), ipos)
       call OLAM_Pack(sea%vmyet,      send_wswm(js), ipos)
       call OLAM_Pack(sea%vmzet,      send_wswm(js), ipos)
       call OLAM_Pack(sea%vmxet_area, send_wswm(js), ipos)
       call OLAM_Pack(sea%vmyet_area, send_wswm(js), ipos)
       call OLAM_Pack(sea%vmzet_area, send_wswm(js), ipos)
       call OLAM_Pack(sea%swmdepth,   send_wswm(js), ipos)
       call OLAM_Pack(sfcg%head1,     send_wsfc(js), ipos)

    elseif (iset == 4) then  ! 'swm_div2d_ex'

       call OLAM_Pack(div2d_ex, send_wswm(js), ipos)

    elseif (iset == 5) then  ! 'swm_diagvel' [call from swm_driver after swm_diagvel]

       call OLAM_Pack(sea%vxe, send_wswm(js), ipos)
       call OLAM_Pack(sea%vye, send_wswm(js), ipos)
       call OLAM_Pack(sea%vze, send_wswm(js), ipos)

    elseif (iset == 6) then  ! 'sfc_driv_end'

       call OLAM_Pack(sfcg%ustar,   send_wsfc(js), ipos)
       call OLAM_Pack(sfcg%wthv,    send_wsfc(js), ipos)
       call OLAM_Pack(sfcg%sfluxt,  send_wsfc(js), ipos)
       call OLAM_Pack(sfcg%sfluxr,  send_wsfc(js), ipos)
       call OLAM_Pack(sfcg%vkmsfc,  send_wsfc(js), ipos)
       call OLAM_Pack(sfcg%cantemp, send_wsfc(js), ipos)
       call OLAM_Pack(sfcg%canrrv,  send_wsfc(js), ipos)
       call OLAM_Pack(sfcg%rough,   send_wsfc(js), ipos)

       call OLAM_Pack(sea%nlev_seaice,  send_wsea(js), ipos)
       call OLAM_Pack(sea%sea_cantemp,  send_wsea(js), ipos)
       call OLAM_Pack(sea%ice_cantemp,  send_wsea(js), ipos)
       call OLAM_Pack(sea%sea_canrrv,   send_wsea(js), ipos)
       call OLAM_Pack(sea%ice_canrrv,   send_wsea(js), ipos)
       call OLAM_Pack(sea%sea_wthv,     send_wsea(js), ipos)
       call OLAM_Pack(sea%ice_wthv,     send_wsea(js), ipos)
       call OLAM_Pack(sea%sea_rough,    send_wsea(js), ipos)
       call OLAM_Pack(sea%ice_rough,    send_wsea(js), ipos)
       call OLAM_Pack(sea%seaicec,      send_wsea(js), ipos)
       call OLAM_Pack(sea%seatc,        send_wsea(js), ipos)
       call OLAM_Pack(sea%seaice_tempk, send_wsea(js), ipos)

       call OLAM_Pack(lake%lake_energy, send_wlake(js), ipos)
       call OLAM_Pack(lake%depth,       send_wlake(js), ipos)

       call OLAM_Pack(land%sfcwater_mass,  send_wland(js), ipos)
       call OLAM_Pack(land%sfcwater_epm2,  send_wland(js), ipos)
       call OLAM_Pack(land%sfcwater_depth, send_wland(js), ipos)
       call OLAM_Pack(land%skncomp,        send_wland(js), ipos)
       call OLAM_Pack(land%veg_fracarea,   send_wland(js), ipos)
       call OLAM_Pack(land%veg_albedo,     send_wland(js), ipos)
       call OLAM_Pack(land%veg_rough,      send_wland(js), ipos)
       call OLAM_Pack(land%veg_temp,       send_wland(js), ipos)
       call OLAM_Pack(land%soil_water,     send_wland(js), ipos)
       call OLAM_Pack(land%soil_energy,    send_wland(js), ipos)
       call OLAM_Pack(land%cosz,           send_wland(js), ipos)
       if (do_chem == 1) then
          call OLAM_Pack(land%ppfd,         send_wland(js), ipos)
          call OLAM_Pack(land%ppfd_diffuse, send_wland(js), ipos)
       endif

    elseif (iset == 7) then  ! 'avgatm'

       call OLAM_Pack(sfcg%vels,     send_wsfc(js), ipos)
       call OLAM_Pack(sfcg%prss,     send_wsfc(js), ipos)
       call OLAM_Pack(sfcg%canexner, send_wsfc(js), ipos)
       call OLAM_Pack(sfcg%rhos,     send_wsfc(js), ipos)
       call OLAM_Pack(sfcg%airtemp,  send_wsfc(js), ipos)
       call OLAM_Pack(sfcg%airtheta, send_wsfc(js), ipos)
       call OLAM_Pack(sfcg%airrrv,   send_wsfc(js), ipos)
       call OLAM_Pack(sfcg%pblh,     send_wsfc(js), ipos)

       call OLAM_Pack(sea%windxe, send_wsea(js), ipos)
       call OLAM_Pack(sea%windye, send_wsea(js), ipos)
       call OLAM_Pack(sea%windze, send_wsea(js), ipos)

    elseif (iset == 8) then  ! 'plot_avg'

       if (present(rvar)) call OLAM_Pack(rvar, send_wsfc(js), ipos)
       if (present(ivar)) call OLAM_Pack(ivar, send_wsfc(js), ipos)

    elseif (iset == 9 .and. present(umwmvar)) then  ! 'umwm'

       call OLAM_Pack(umwmvar, send_wsea(js), ipos)

    endif
  end subroutine pack_buf
#endif

end subroutine mpi_send_wsfc

!===============================================================================

subroutine mpi_send_vsfc(set, watflux, energyflux, vc_ex)

  ! Subroutine to perform a parallel MPI send of a "VSFC group"
  ! of field variables

#ifdef OLAM_MPI
  use mpi_f08,   only: MPI_Isend, MPI_Waitany, MPI_Testsome, MPI_BYTE, &
                       MPI_STATUS_IGNORE, MPI_STATUSES_IGNORE
  use mem_para,  only: MPI_COMM_OLAM
  use misc_coms, only: nthreads
  !$ use omp_lib, only: omp_in_parallel
#endif

  use mem_sfcg,   only: sfcg, itab_vsfc, mvsfc
  use mem_land,   only: nzg
  use oname_coms, only: nl

  implicit none (external, type)

  character(*), optional, intent(in)    :: set
  real,         optional, intent(inout) :: watflux   (nzg,mvsfc)
  real,         optional, intent(inout) :: energyflux(nzg,mvsfc)
  real,         optional, intent(inout) :: vc_ex         (mvsfc)

#ifdef OLAM_MPI

  integer       :: ipos, iset, j, jsend
  logical, save :: firstime = .true.
  !$ integer    :: jtmp, n_posted, ncomp, k
  !$ integer    :: isize(16,nsends_vsfc), indices(nsends_vsfc)
  !$ logical    :: posted(nsends_vsfc)

  iset = 0
  if (present(set)) then
     if (set == 'swm_hflux') iset = 1
  endif

  if (nsends_vsfc == 0) return

  !$ if (nthreads > 1) then
  !$    if (omp_in_parallel()) then
  !$omp    master
  !$       if (nsends_vsfc > 1) then
  !$          call send_parallel()
  !$       else
  !$          call send_serial()
  !$       endif
  !$       icurr_vsfc = mod(icurr_vsfc,2) + 1
  !$       inext_vsfc = mod(inext_vsfc,2) + 1
  !$       if (firstime) firstime = .false.
  !$omp    end master
  !$omp    barrier
  !$    else
  !$       if (nsends_vsfc > 1) then
  !$omp       parallel shared(isize)
  !$omp       master
  !$             call send_parallel()
  !$omp       end master
  !$omp       end parallel
  !$       else
  !$          call send_serial()
  !$       endif
  !$       icurr_vsfc = mod(icurr_vsfc,2) + 1
  !$       inext_vsfc = mod(inext_vsfc,2) + 1
  !$       if (firstime) firstime = .false.
  !$    endif
  !$ else

     call send_serial()

     icurr_vsfc = mod(icurr_vsfc,2) + 1
     inext_vsfc = mod(inext_vsfc,2) + 1

     if (firstime) firstime = .false.

  !$ endif

contains

  subroutine send_serial()
    implicit none (external, type)
    do j = 1, nsends_vsfc
       if (firstime) then
          jsend = j
       else
          ! Make sure previous send is finished
          call MPI_Waitany(nsends_vsfc, ireqs_vsfc(:,icurr_vsfc), jsend, MPI_STATUS_IGNORE)
       endif

       call pack_buf(jsend, ipos)

       call MPI_Isend(send_vsfc(jsend)%buff, ipos, MPI_BYTE, &
                      send_vsfc(jsend)%iremote, itag_vsfc, MPI_COMM_OLAM, &
                      ireqs_vsfc(jsend,inext_vsfc))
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
  !$      do jsend = 1, nsends_vsfc
  !$omp       task firstprivate(jsend) private(ipos) shared(isize)
  !$            call pack_buf(jsend, ipos)
  !$omp         atomic write release
  !$            isize(1,jsend) = ipos
  !$omp       end task
  !$      enddo
  !$      jtmp = nsends_vsfc
  !$   endif
  !$
  !$   do while (jtmp < nsends_vsfc .or. n_posted < nsends_vsfc)
  !$      if (jtmp < nsends_vsfc) then
  !$         call MPI_Testsome(nsends_vsfc, ireqs_vsfc(:,icurr_vsfc), ncomp, indices, MPI_STATUSES_IGNORE)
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
  !$         do j = 1, nsends_vsfc
  !$            if (posted(j)) cycle
  !$omp         atomic read acquire
  !$            ipos = isize(1,j)
  !$            if (ipos < 0) cycle
  !$            posted(j) = .true.
  !$            n_posted  = n_posted + 1
  !$            call MPI_Isend(send_vsfc(j)%buff, ipos, MPI_BYTE, &
  !$                           send_vsfc(j)%iremote, itag_vsfc, MPI_COMM_OLAM, &
  !$                           ireqs_vsfc(j,inext_vsfc))
  !$         enddo
  !$      endif
  !$omp   taskyield
  !$   enddo
  !$ end subroutine send_parallel

  subroutine pack_buf(js, ipos)
    implicit none (external, type)
    integer, intent(in)  :: js
    integer, intent(out) :: ipos
    integer :: jpts, ivsfc, iw1, iw2

    ipos = 0

    if (present(watflux)) then  ! follows ivsfc horiz flux loop in surface_driver

       call OLAM_Pack(watflux,    send_vsfc(js), ipos)
       call OLAM_Pack(energyflux, send_vsfc(js), ipos)

    elseif (present(vc_ex)) then  ! follows vc_ex computation in swm_progv

       call OLAM_Pack(vc_ex, send_vswm(js), ipos)

    elseif (iset == 1 .and. nl%igw_spinup /= 1) then  ! Updates from swm_hflux; limited to swm_active points

       call OLAM_Pack(sfcg%hflux_wat, send_vswm(js), ipos)
       call OLAM_Pack(sfcg%hflux_enr, send_vswm(js), ipos)
       call OLAM_Pack(sfcg%hflux_vxe, send_vswm(js), ipos)
       call OLAM_Pack(sfcg%hflux_vye, send_vswm(js), ipos)
       call OLAM_Pack(sfcg%hflux_vze, send_vswm(js), ipos)
       call OLAM_Pack(sfcg%vmp      , send_vswm(js), ipos)
       call OLAM_Pack(sfcg%vmc      , send_vswm(js), ipos)
       call OLAM_Pack(sfcg%vc       , send_vswm(js), ipos)

    else  ! follows swm_progv call in swm_driver

       call OLAM_Pack(sfcg%vmc, send_vswm(js), ipos)
       call OLAM_Pack(sfcg%vc , send_vswm(js), ipos)

    endif

  end subroutine pack_buf
#endif

end subroutine mpi_send_vsfc

!===============================================================================

subroutine mpi_send_msfc(vort)

  ! Subroutine to perform a parallel MPI send of a "MSFC group"
  ! of field variables

#ifdef OLAM_MPI
  use mpi_f08,   only: MPI_Isend, MPI_Waitany, MPI_Testsome, MPI_BYTE, &
                       MPI_STATUS_IGNORE, MPI_STATUSES_IGNORE
  use mem_para,  only: MPI_COMM_OLAM
  use misc_coms, only: nthreads
  !$ use omp_lib, only: omp_in_parallel
#endif

  use mem_sfcg, only: mmsfc

  implicit none (external, type)

  real, optional, intent(inout) :: vort(mmsfc)

#ifdef OLAM_MPI

  integer       :: ipos, j, jsend
  logical, save :: firstime = .true.
  !$ integer    :: jtmp, n_posted, ncomp, k
  !$ integer    :: isize(16,nsends_msfc), indices(nsends_msfc)
  !$ logical    :: posted(nsends_msfc)

  if (nsends_msfc == 0) return

  !$ if (nthreads > 1) then
  !$    if (omp_in_parallel()) then
  !$omp    master
  !$       if (nsends_msfc > 1) then
  !$          call send_parallel()
  !$       else
  !$          call send_serial()
  !$       endif
  !$       icurr_msfc = mod(icurr_msfc,2) + 1
  !$       inext_msfc = mod(inext_msfc,2) + 1
  !$       if (firstime) firstime = .false.
  !$omp    end master
  !$omp    barrier
  !$    else
  !$       if (nsends_msfc > 1) then
  !$omp       parallel shared(isize)
  !$omp       master
  !$             call send_parallel()
  !$omp       end master
  !$omp       end parallel
  !$       else
  !$          call send_serial()
  !$       endif
  !$       icurr_msfc = mod(icurr_msfc,2) + 1
  !$       inext_msfc = mod(inext_msfc,2) + 1
  !$       if (firstime) firstime = .false.
  !$    endif
  !$ else

     call send_serial()

     icurr_msfc = mod(icurr_msfc,2) + 1
     inext_msfc = mod(inext_msfc,2) + 1

     if (firstime) firstime = .false.

  !$ endif

contains

  subroutine send_serial()
    implicit none (external, type)
    do j = 1, nsends_msfc
       if (firstime) then
          jsend = j
       else
          ! Make sure previous send is finished
          call MPI_Waitany(nsends_msfc, ireqs_msfc(:,icurr_msfc), jsend, MPI_STATUS_IGNORE)
       endif

       call pack_buf(jsend, ipos)

       call MPI_Isend(send_msfc(jsend)%buff, ipos, MPI_BYTE, &
                      send_msfc(jsend)%iremote, itag_msfc, MPI_COMM_OLAM, &
                      ireqs_msfc(jsend,inext_msfc))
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
  !$      do jsend = 1, nsends_msfc
  !$omp       task firstprivate(jsend) private(ipos) shared(isize)
  !$            call pack_buf(jsend, ipos)
  !$omp         atomic write release
  !$            isize(1,jsend) = ipos
  !$omp       end task
  !$      enddo
  !$      jtmp = nsends_msfc
  !$   endif
  !$
  !$   do while (jtmp < nsends_msfc .or. n_posted < nsends_msfc)
  !$      if (jtmp < nsends_msfc) then
  !$         call MPI_Testsome(nsends_msfc, ireqs_msfc(:,icurr_msfc), ncomp, indices, MPI_STATUSES_IGNORE)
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
  !$         do j = 1, nsends_msfc
  !$            if (posted(j)) cycle
  !$omp         atomic read acquire
  !$            ipos = isize(1,j)
  !$            if (ipos < 0) cycle
  !$            posted(j) = .true.
  !$            n_posted  = n_posted + 1
  !$            call MPI_Isend(send_msfc(j)%buff, ipos, MPI_BYTE, &
  !$                           send_msfc(j)%iremote, itag_msfc, MPI_COMM_OLAM, &
  !$                           ireqs_msfc(j,inext_msfc))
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
    if (present(vort)) call OLAM_Pack(vort, send_msfc(js), ipos)

  end subroutine pack_buf
#endif

end subroutine mpi_send_msfc

!=============================================================================

subroutine mpi_recv_wsfc(set, soil_watfrac, div2d_ex, umwmvar, rvar, ivar)

  ! Subroutine to perform a parallel MPI receive of a "WSFC group"
  ! of field variables

#ifdef OLAM_MPI
  use mpi_f08,   only: MPI_Status, MPI_Waitany, MPI_Testsome, MPI_BYTE, MPI_Irecv, &
                       MPI_Get_count
  use mem_para,  only: MPI_COMM_OLAM
  use misc_coms, only: nthreads
  !$ use omp_lib, only: omp_in_parallel
#endif

  use mem_sfcg,    only: sfcg, mwsfc
  use sea_coms,    only: nzi
  use mem_land,    only: nzg, nzs_max, mland, land, omland
  use mem_lake,    only: lake, omlake
  use mem_sea,     only: sea, msea, omsea
  use misc_coms,   only: do_chem, io6
  use umwm_module, only: om, pm

  implicit none (external, type)

  character(*),      intent(in)    :: set
  real,    optional, intent(inout) :: soil_watfrac(nzg,mland)
  real,    optional, intent(inout) :: div2d_ex(msea)
  real,    optional, intent(inout) :: rvar(mwsfc)
  integer, optional, intent(inout) :: ivar(mwsfc)
  real,    optional, intent(inout) :: umwmvar(om,pm,msea)

#ifdef OLAM_MPI

  integer          :: ipos, nsize, iset, j, jrecv
  type(MPI_Status) :: status
  !$ integer       :: jtmp, n_posted, ncomp, k
  !$ integer       :: indices(nrecvs_wsfc)
  !$ type(MPI_Status) :: statuses(nrecvs_wsfc)
  !$ logical       :: ready(16,nrecvs_wsfc), posted(nrecvs_wsfc), is_ready

  select case (set)
  case('head')
     iset = 1
  case('swm_grad')
     iset = 2
  case('swm_progw')
     iset = 3
  case('swm_div2d_ex')
     iset = 4
  case('swm_diagvel')
     iset = 5
  case('sfc_driv_end')
     iset = 6
  case('avgatm')
     iset = 7
  case('plot_avg')
     iset = 8
  case('umwm')
     iset = 9
  case default
     iset = 0
  end select

  if (iset == 0) then
     write(io6,*) "Illegal value of set in mpi_recv_wsfc."
     write(io6,*) "Returning without sending data."
     return
  endif

  if (nrecvs_wsfc == 0) return

  !$ if (nthreads > 1) then
  !$    if (omp_in_parallel()) then
  !$omp    master
  !$       if (nrecvs_wsfc > 1) then
  !$          call recv_parallel()
  !$       else
  !$          call recv_serial()
  !$       endif
  !$omp    end master
  !$omp    barrier
  !$    else
  !$       if (nrecvs_wsfc > 1) then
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
    do j = 1, nrecvs_wsfc
       call MPI_Waitany(nrecvs_wsfc, ireqr_wsfc(:,icurr_wsfc), jrecv, status)
       call MPI_Get_count(status, MPI_BYTE, nsize)

       ipos = 0
       if (nsize /= 0) call unpack_buf(jrecv, ipos)

       ! Check that recvs matched all of the sends!
       if (ipos /= nsize) write(*,'(1x,A,I0,1x,I0)') &
            "Error in mpi_recv_wsfc: recv size does not match send ", ipos, nsize

       call MPI_Irecv(recv_wsfc(jrecv)%buff, recv_wsfc(jrecv)%nbytes, MPI_BYTE, &
                      recv_wsfc(jrecv)%iremote, itag_wsfc, MPI_COMM_OLAM,       &
                      ireqr_wsfc(jrecv,inext_wsfc))
    enddo
  end subroutine recv_serial

  !$ subroutine recv_parallel()
  !$   implicit none (external, type)
  !$   ready(1,:) = .false.
  !$   posted(:)  = .false.
  !$   jtmp       = 0
  !$   n_posted   = 0
  !$
  !$   do while (jtmp < nrecvs_wsfc .or. n_posted < nrecvs_wsfc)
  !$      if (jtmp < nrecvs_wsfc) then
  !$         call MPI_Testsome(nrecvs_wsfc, ireqr_wsfc(:,icurr_wsfc), ncomp, indices, statuses)
  !$         if (ncomp > 0) then
  !$            do k = 1, ncomp
  !$               jrecv = indices(k)
  !$               jtmp  = jtmp + 1
  !$               call MPI_Get_count(statuses(k), MPI_BYTE, nsize)
  !$
  !$omp            task firstprivate(jrecv,nsize) private(ipos) shared(ready) if(nsize > 0)
  !$                  ipos = 0
  !$                  if (nsize /= 0) call unpack_buf(jrecv, ipos)
  !$                  if (ipos /= nsize) write(*,'(1x,A,I0,1x,I0)') &
  !$                       "Error in mpi_recv_wsfc: recv size does not match send ", ipos, nsize
  !$omp               atomic write release
  !$                  ready(1,jrecv) = .true.
  !$omp            end task
  !$            enddo
  !$         endif
  !$      endif
  !$
  !$      if (n_posted < jtmp) then
  !$         do j = 1, nrecvs_wsfc
  !$            if (posted(j)) cycle
  !$omp         atomic read acquire
  !$            is_ready = ready(1,j)
  !$            if (.not. is_ready) cycle
  !$            posted(j) = .true.
  !$            n_posted  = n_posted + 1
  !$            call MPI_Irecv(recv_wsfc(j)%buff, recv_wsfc(j)%nbytes, MPI_BYTE, &
  !$                           recv_wsfc(j)%iremote, itag_wsfc, MPI_COMM_OLAM,    &
  !$                           ireqr_wsfc(j,inext_wsfc))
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

    if (iset == 1) then

       call OLAM_Unpack(recv_wland(jr), ipos, land%head)
       call OLAM_Unpack(recv_wland(jr), ipos, soil_watfrac)

    elseif (iset == 2) then

       call OLAM_Unpack(recv_wswm(jr), ipos, sea%gxps_vxe)
       call OLAM_Unpack(recv_wswm(jr), ipos, sea%gxps_vye)
       call OLAM_Unpack(recv_wswm(jr), ipos, sea%gxps_vze)
       call OLAM_Unpack(recv_wswm(jr), ipos, sea%gyps_vxe)
       call OLAM_Unpack(recv_wswm(jr), ipos, sea%gyps_vye)
       call OLAM_Unpack(recv_wswm(jr), ipos, sea%gyps_vze)

    elseif (iset == 3) then

       call OLAM_Unpack(recv_wswm(jr), ipos, sea%vmxet)
       call OLAM_Unpack(recv_wswm(jr), ipos, sea%vmyet)
       call OLAM_Unpack(recv_wswm(jr), ipos, sea%vmzet)
       call OLAM_Unpack(recv_wswm(jr), ipos, sea%vmxet_area)
       call OLAM_Unpack(recv_wswm(jr), ipos, sea%vmyet_area)
       call OLAM_Unpack(recv_wswm(jr), ipos, sea%vmzet_area)
       call OLAM_Unpack(recv_wswm(jr), ipos, sea%swmdepth)
       call OLAM_Unpack(recv_wsfc(jr), ipos, sfcg%head1)

    elseif (iset == 4) then

       call OLAM_Unpack(recv_wswm(jr), ipos, div2d_ex)

    elseif (iset == 5) then

       call OLAM_Unpack(recv_wswm(jr), ipos, sea%vxe)
       call OLAM_Unpack(recv_wswm(jr), ipos, sea%vye)
       call OLAM_Unpack(recv_wswm(jr), ipos, sea%vze)

    elseif (iset == 6) then

       call OLAM_Unpack(recv_wsfc(jr), ipos, sfcg%ustar)
       call OLAM_Unpack(recv_wsfc(jr), ipos, sfcg%wthv)
       call OLAM_Unpack(recv_wsfc(jr), ipos, sfcg%sfluxt)
       call OLAM_Unpack(recv_wsfc(jr), ipos, sfcg%sfluxr)
       call OLAM_Unpack(recv_wsfc(jr), ipos, sfcg%vkmsfc)
       call OLAM_Unpack(recv_wsfc(jr), ipos, sfcg%cantemp)
       call OLAM_Unpack(recv_wsfc(jr), ipos, sfcg%canrrv)
       call OLAM_Unpack(recv_wsfc(jr), ipos, sfcg%rough)

       call OLAM_Unpack(recv_wsea(jr), ipos, sea%nlev_seaice)
       call OLAM_Unpack(recv_wsea(jr), ipos, sea%sea_cantemp)
       call OLAM_Unpack(recv_wsea(jr), ipos, sea%ice_cantemp)
       call OLAM_Unpack(recv_wsea(jr), ipos, sea%sea_canrrv)
       call OLAM_Unpack(recv_wsea(jr), ipos, sea%ice_canrrv)
       call OLAM_Unpack(recv_wsea(jr), ipos, sea%sea_wthv)
       call OLAM_Unpack(recv_wsea(jr), ipos, sea%ice_wthv)
       call OLAM_Unpack(recv_wsea(jr), ipos, sea%sea_rough)
       call OLAM_Unpack(recv_wsea(jr), ipos, sea%ice_rough)
       call OLAM_Unpack(recv_wsea(jr), ipos, sea%seaicec)
       call OLAM_Unpack(recv_wsea(jr), ipos, sea%seatc)
       call OLAM_Unpack(recv_wsea(jr), ipos, sea%seaice_tempk)

       call OLAM_Unpack(recv_wlake(jr), ipos, lake%lake_energy)
       call OLAM_Unpack(recv_wlake(jr), ipos, lake%depth)

       call OLAM_Unpack(recv_wland(jr), ipos, land%sfcwater_mass)
       call OLAM_Unpack(recv_wland(jr), ipos, land%sfcwater_epm2)
       call OLAM_Unpack(recv_wland(jr), ipos, land%sfcwater_depth)
       call OLAM_Unpack(recv_wland(jr), ipos, land%skncomp)
       call OLAM_Unpack(recv_wland(jr), ipos, land%veg_fracarea)
       call OLAM_Unpack(recv_wland(jr), ipos, land%veg_albedo)
       call OLAM_Unpack(recv_wland(jr), ipos, land%veg_rough)
       call OLAM_Unpack(recv_wland(jr), ipos, land%veg_temp)
       call OLAM_Unpack(recv_wland(jr), ipos, land%soil_water)
       call OLAM_Unpack(recv_wland(jr), ipos, land%soil_energy)
       call OLAM_Unpack(recv_wland(jr), ipos, land%cosz)
       if (do_chem == 1) then
          call OLAM_Unpack(recv_wland(jr), ipos, land%ppfd)
          call OLAM_Unpack(recv_wland(jr), ipos, land%ppfd_diffuse)
       endif

    elseif (iset == 7) then

       call OLAM_Unpack(recv_wsfc(jr), ipos, sfcg%vels)
       call OLAM_Unpack(recv_wsfc(jr), ipos, sfcg%prss)
       call OLAM_Unpack(recv_wsfc(jr), ipos, sfcg%canexner)
       call OLAM_Unpack(recv_wsfc(jr), ipos, sfcg%rhos)
       call OLAM_Unpack(recv_wsfc(jr), ipos, sfcg%airtemp)
       call OLAM_Unpack(recv_wsfc(jr), ipos, sfcg%airtheta)
       call OLAM_Unpack(recv_wsfc(jr), ipos, sfcg%airrrv)
       call OLAM_Unpack(recv_wsfc(jr), ipos, sfcg%pblh)

       call OLAM_Unpack(recv_wsea(jr), ipos, sea%windxe)
       call OLAM_Unpack(recv_wsea(jr), ipos, sea%windye)
       call OLAM_Unpack(recv_wsea(jr), ipos, sea%windze)

    elseif (iset == 8) then

       if (present(rvar)) call OLAM_Unpack(recv_wsfc(jr), ipos, rvar)
       if (present(ivar)) call OLAM_Unpack(recv_wsfc(jr), ipos, ivar)

    elseif (iset == 9 .and. present(umwmvar)) then

       call OLAM_Unpack(recv_wsea(jr), ipos, umwmvar)

    endif
  end subroutine unpack_buf

#endif

end subroutine mpi_recv_wsfc

!=============================================================================

subroutine mpi_recv_vsfc(set, watflux, energyflux, vc_ex)

  ! Subroutine to perform a parallel MPI receive of a "VSFC group"
  ! of field variables

#ifdef OLAM_MPI
  use mpi_f08,   only: MPI_Status, MPI_Waitany, MPI_Testsome, MPI_BYTE, MPI_Irecv, &
                       MPI_Get_count
  use mem_para,  only: MPI_COMM_OLAM
  use misc_coms, only: nthreads
  !$ use omp_lib, only: omp_in_parallel
#endif

  use mem_sfcg,   only: sfcg, mvsfc, itab_vsfc
  use mem_land,   only: nzg
  use oname_coms, only: nl

  implicit none (external, type)

  character(*), optional, intent(in) :: set
  real, optional, intent(inout) :: watflux   (nzg,mvsfc)
  real, optional, intent(inout) :: energyflux(nzg,mvsfc)
  real, optional, intent(inout) :: vc_ex         (mvsfc)

#ifdef OLAM_MPI

  integer          :: ipos, nsize, iset, j, jrecv
  type(MPI_Status) :: status
  !$ integer       :: jtmp, n_posted, ncomp, k
  !$ integer       :: indices(nrecvs_vsfc)
  !$ type(MPI_Status) :: statuses(nrecvs_vsfc)
  !$ logical       :: ready(16,nrecvs_vsfc), posted(nrecvs_vsfc), is_ready

  iset = 0
  if (present(set)) then
     if (set == 'swm_hflux') iset = 1
  endif

  if (nrecvs_vsfc == 0) return

  !$ if (nthreads > 1) then
  !$    if (omp_in_parallel()) then
  !$omp    master
  !$       if (nrecvs_vsfc > 1) then
  !$          call recv_parallel()
  !$       else
  !$          call recv_serial()
  !$       endif
  !$omp    end master
  !$omp    barrier
  !$    else
  !$       if (nrecvs_vsfc > 1) then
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
    do j = 1, nrecvs_vsfc
       call MPI_Waitany(nrecvs_vsfc, ireqr_vsfc(:,icurr_vsfc), jrecv, status)
       call MPI_Get_count(status, MPI_BYTE, nsize)

       ipos = 0
       if (nsize /= 0) call unpack_buf(jrecv, ipos)

       ! Check that recvs matched all of the sends!
       if (ipos /= nsize) write(*,'(1x,A,I0,1x,I0)') &
            "Error in mpi_recv_vsfc: recv size does not match send ", ipos, nsize

       call MPI_Irecv(recv_vsfc(jrecv)%buff, recv_vsfc(jrecv)%nbytes, MPI_BYTE, &
                      recv_vsfc(jrecv)%iremote, itag_vsfc, MPI_COMM_OLAM,       &
                      ireqr_vsfc(jrecv,inext_vsfc))
    enddo
  end subroutine recv_serial

  !$ subroutine recv_parallel()
  !$   implicit none (external, type)
  !$   ready(1,:) = .false.
  !$   posted(:)  = .false.
  !$   jtmp       = 0
  !$   n_posted   = 0
  !$
  !$   do while (jtmp < nrecvs_vsfc .or. n_posted < nrecvs_vsfc)
  !$      if (jtmp < nrecvs_vsfc) then
  !$         call MPI_Testsome(nrecvs_vsfc, ireqr_vsfc(:,icurr_vsfc), ncomp, indices, statuses)
  !$         if (ncomp > 0) then
  !$            do k = 1, ncomp
  !$               jrecv = indices(k)
  !$               jtmp  = jtmp + 1
  !$               call MPI_Get_count(statuses(k), MPI_BYTE, nsize)
  !$
  !$omp            task firstprivate(jrecv,nsize) private(ipos) shared(ready) if(nsize > 0)
  !$                  ipos = 0
  !$                  if (nsize /= 0) call unpack_buf(jrecv, ipos)
  !$                  if (ipos /= nsize) write(*,'(1x,A,I0,1x,I0)') &
  !$                       "Error in mpi_recv_vsfc: recv size does not match send ", ipos, nsize
  !$omp               atomic write release
  !$                  ready(1,jrecv) = .true.
  !$omp            end task
  !$            enddo
  !$         endif
  !$      endif
  !$
  !$      if (n_posted < jtmp) then
  !$         do j = 1, nrecvs_vsfc
  !$            if (posted(j)) cycle
  !$omp         atomic read acquire
  !$            is_ready = ready(1,j)
  !$            if (.not. is_ready) cycle
  !$            posted(j) = .true.
  !$            n_posted  = n_posted + 1
  !$            call MPI_Irecv(recv_vsfc(j)%buff, recv_vsfc(j)%nbytes, MPI_BYTE, &
  !$                           recv_vsfc(j)%iremote, itag_vsfc, MPI_COMM_OLAM,    &
  !$                           ireqr_vsfc(j,inext_vsfc))
  !$         enddo
  !$      endif
  !$omp   taskyield
  !$   enddo
  !$ end subroutine recv_parallel

  subroutine unpack_buf(jr, ipos)
    implicit none (external, type)
    integer, intent(in)  :: jr
    integer, intent(out) :: ipos
    integer :: jpts, ivsfc, iw1, iw2

    ipos = 0

    if (present(watflux)) then  ! follows ivsfc horiz flux loop in surface_driver

       call OLAM_Unpack(recv_vsfc(jr), ipos, watflux)
       call OLAM_Unpack(recv_vsfc(jr), ipos, energyflux)

    elseif (present(vc_ex)) then  ! follows vc_ex computation in swm_progv

       call OLAM_Unpack(recv_vswm(jr), ipos, vc_ex)

    elseif (iset == 1 .and. nl%igw_spinup /= 1) then  ! Updates from swm_hflux; limited to swm_active points

       call OLAM_Unpack(recv_vswm(jr), ipos, sfcg%hflux_wat)
       call OLAM_Unpack(recv_vswm(jr), ipos, sfcg%hflux_enr)
       call OLAM_Unpack(recv_vswm(jr), ipos, sfcg%hflux_vxe)
       call OLAM_Unpack(recv_vswm(jr), ipos, sfcg%hflux_vye)
       call OLAM_Unpack(recv_vswm(jr), ipos, sfcg%hflux_vze)
       call OLAM_Unpack(recv_vswm(jr), ipos, sfcg%vmp      )
       call OLAM_Unpack(recv_vswm(jr), ipos, sfcg%vmc      )
       call OLAM_Unpack(recv_vswm(jr), ipos, sfcg%vc       )

    else  ! follows swm_progv call in swm_driver

       call OLAM_Unpack(recv_vswm(jr), ipos, sfcg%vmc)
       call OLAM_Unpack(recv_vswm(jr), ipos, sfcg%vc )

    endif

  end subroutine unpack_buf

#endif

end subroutine mpi_recv_vsfc

!=============================================================================

subroutine mpi_recv_msfc(vort)

  ! Subroutine to perform a parallel MPI receive of a "VSFC group"
  ! of field variables

#ifdef OLAM_MPI
  use mpi_f08,   only: MPI_Status, MPI_Waitany, MPI_Testsome, MPI_BYTE, MPI_Irecv, &
                       MPI_Get_count
  use mem_para,  only: MPI_COMM_OLAM
  use misc_coms, only: nthreads
  !$ use omp_lib, only: omp_in_parallel
#endif

  use mem_sfcg, only: mmsfc

  implicit none (external, type)

  real, optional, intent(inout) :: vort(mmsfc)

#ifdef OLAM_MPI

  integer          :: ipos, nsize, j, jrecv
  type(MPI_Status) :: status
  !$ integer       :: jtmp, n_posted, ncomp, k
  !$ integer       :: indices(nrecvs_msfc)
  !$ type(MPI_Status) :: statuses(nrecvs_msfc)
  !$ logical       :: ready(16,nrecvs_msfc), posted(nrecvs_msfc), is_ready

  if (nrecvs_msfc == 0) return

  !$ if (nthreads > 1) then
  !$    if (omp_in_parallel()) then
  !$omp    master
  !$       if (nrecvs_msfc > 1) then
  !$          call recv_parallel()
  !$       else
  !$          call recv_serial()
  !$       endif
  !$omp    end master
  !$omp    barrier
  !$    else
  !$       if (nrecvs_msfc > 1) then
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
    do j = 1, nrecvs_msfc
       call MPI_Waitany(nrecvs_msfc, ireqr_msfc(:,icurr_msfc), jrecv, status)
       call MPI_Get_count(status, MPI_BYTE, nsize)

       ipos = 0
       if (nsize /= 0) call unpack_buf(jrecv, ipos)

       ! Check that recvs matched all of the sends!
       if (ipos /= nsize) write(*,'(1x,A,I0,1x,I0)') &
            "Error in mpi_recv_msfc: recv size does not match send ", ipos, nsize

       call MPI_Irecv(recv_msfc(jrecv)%buff, recv_msfc(jrecv)%nbytes, MPI_BYTE, &
                      recv_msfc(jrecv)%iremote, itag_msfc, MPI_COMM_OLAM,       &
                      ireqr_msfc(jrecv,inext_msfc))
    enddo
  end subroutine recv_serial

  !$ subroutine recv_parallel()
  !$   implicit none (external, type)
  !$   ready(1,:) = .false.
  !$   posted(:)  = .false.
  !$   jtmp       = 0
  !$   n_posted   = 0
  !$
  !$   do while (jtmp < nrecvs_msfc .or. n_posted < nrecvs_msfc)
  !$      if (jtmp < nrecvs_msfc) then
  !$         call MPI_Testsome(nrecvs_msfc, ireqr_msfc(:,icurr_msfc), ncomp, indices, statuses)
  !$         if (ncomp > 0) then
  !$            do k = 1, ncomp
  !$               jrecv = indices(k)
  !$               jtmp  = jtmp + 1
  !$               call MPI_Get_count(statuses(k), MPI_BYTE, nsize)
  !$
  !$omp            task firstprivate(jrecv,nsize) private(ipos) shared(ready) if(nsize > 0)
  !$                  ipos = 0
  !$                  if (nsize /= 0) call unpack_buf(jrecv, ipos)
  !$                  if (ipos /= nsize) write(*,'(1x,A,I0,1x,I0)') &
  !$                       "Error in mpi_recv_msfc: recv size does not match send ", ipos, nsize
  !$omp               atomic write release
  !$                  ready(1,jrecv) = .true.
  !$omp            end task
  !$            enddo
  !$         endif
  !$      endif
  !$
  !$      if (n_posted < jtmp) then
  !$         do j = 1, nrecvs_msfc
  !$            if (posted(j)) cycle
  !$omp         atomic read acquire
  !$            is_ready = ready(1,j)
  !$            if (.not. is_ready) cycle
  !$            posted(j) = .true.
  !$            n_posted  = n_posted + 1
  !$            call MPI_Irecv(recv_msfc(j)%buff, recv_msfc(j)%nbytes, MPI_BYTE, &
  !$                           recv_msfc(j)%iremote, itag_msfc, MPI_COMM_OLAM,    &
  !$                           ireqr_msfc(j,inext_msfc))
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
    if (present(vort)) call OLAM_Unpack(recv_msfc(jr), ipos, vort)
  end subroutine unpack_buf

#endif

end subroutine mpi_recv_msfc

!===============================================================================

subroutine olam_mpi_sfc_stop()

#ifdef OLAM_MPI
  use mpi_f08,   only: MPI_Cancel, MPI_REQUEST_NULL, MPI_Testall, MPI_STATUSES_IGNORE, &
                       operator(/=)
  use misc_coms, only: iparallel
  use mem_para,  only: olam_mpi_barrier
#endif

  implicit none (external, type)

#ifdef OLAM_MPI

  integer :: jrecv, ii, jsend
  logical :: flags

  if (iparallel == 1) then

     ! First make sure all processes are here so that all sends are finished

     call olam_mpi_barrier()

     ! Cancel any pending communication

     do ii = 1, 2

        do jrecv = 1, nrecvs_wsfc
           if (ireqr_wsfc(jrecv,ii) /= MPI_REQUEST_NULL) then
              call MPI_Cancel(ireqr_wsfc(jrecv,ii))
           endif
        enddo

        do jsend = 1, nsends_wsfc
           if (ireqs_wsfc(jsend,ii) /= MPI_REQUEST_NULL) then
              call MPI_Cancel(ireqs_wsfc(jsend,ii))
           endif
        enddo

        do jrecv = 1, nrecvs_vsfc
           if (ireqr_vsfc(jrecv,ii) /= MPI_REQUEST_NULL) then
              call MPI_Cancel(ireqr_vsfc(jrecv,ii))
           endif
        enddo

        do jsend = 1, nsends_vsfc
           if (ireqs_vsfc(jsend,ii) /= MPI_REQUEST_NULL) then
              call MPI_Cancel(ireqs_vsfc(jsend,ii))
           endif
        enddo

        do jrecv = 1, nrecvs_msfc
           if (ireqr_msfc(jrecv,ii) /= MPI_REQUEST_NULL) then
              call MPI_Cancel(ireqr_msfc(jrecv,ii))
           endif
        enddo

        do jsend = 1, nsends_msfc
           if (ireqs_msfc(jsend,ii) /= MPI_REQUEST_NULL) then
              call MPI_Cancel(ireqs_msfc(jsend,ii))
           endif
        enddo

     enddo

     ! Test that all communication requests have been completed or cancelled

     call olam_mpi_barrier()

     call MPI_Testall(nrecvs_wsfc, ireqr_wsfc(:,1), flags, MPI_STATUSES_IGNORE)
     call MPI_Testall(nrecvs_wsfc, ireqr_wsfc(:,2), flags, MPI_STATUSES_IGNORE)

     call MPI_Testall(nsends_wsfc, ireqs_wsfc(:,1), flags, MPI_STATUSES_IGNORE)
     call MPI_Testall(nsends_wsfc, ireqs_wsfc(:,2), flags, MPI_STATUSES_IGNORE)

     call MPI_Testall(nrecvs_vsfc, ireqr_vsfc(:,1), flags, MPI_STATUSES_IGNORE)
     call MPI_Testall(nrecvs_vsfc, ireqr_vsfc(:,2), flags, MPI_STATUSES_IGNORE)

     call MPI_Testall(nsends_vsfc, ireqs_vsfc(:,1), flags, MPI_STATUSES_IGNORE)
     call MPI_Testall(nsends_vsfc, ireqs_vsfc(:,2), flags, MPI_STATUSES_IGNORE)

     call MPI_Testall(nrecvs_msfc, ireqr_msfc(:,1), flags, MPI_STATUSES_IGNORE)
     call MPI_Testall(nrecvs_msfc, ireqr_msfc(:,2), flags, MPI_STATUSES_IGNORE)

     call MPI_Testall(nsends_msfc, ireqs_msfc(:,1), flags, MPI_STATUSES_IGNORE)
     call MPI_Testall(nsends_msfc, ireqs_msfc(:,2), flags, MPI_STATUSES_IGNORE)

     call olam_mpi_barrier()

  endif

  ! Deallocate unused arrays

  if (allocated(send_wsfc)) deallocate(send_wsfc)
  if (allocated(recv_wsfc)) deallocate(recv_wsfc)

  if (allocated(send_vsfc)) deallocate(send_vsfc)
  if (allocated(recv_vsfc)) deallocate(recv_vsfc)

  if (allocated(send_msfc)) deallocate(send_msfc)
  if (allocated(recv_msfc)) deallocate(recv_msfc)

  if (allocated(ireqs_wsfc)) deallocate(ireqs_wsfc)
  if (allocated(ireqr_wsfc)) deallocate(ireqr_wsfc)

  if (allocated(ireqs_vsfc)) deallocate(ireqs_vsfc)
  if (allocated(ireqr_vsfc)) deallocate(ireqr_vsfc)

  if (allocated(ireqs_msfc)) deallocate(ireqs_msfc)
  if (allocated(ireqr_msfc)) deallocate(ireqr_msfc)

#endif

end subroutine olam_mpi_sfc_stop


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

End Module olam_mpi_sfc
