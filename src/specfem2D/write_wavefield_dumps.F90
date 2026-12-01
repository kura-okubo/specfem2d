!========================================================================
!
!                            S P E C F E M 2 D
!                            -----------------
!
!     Main historical authors: Dimitri Komatitsch and Jeroen Tromp
!                        Princeton University, USA
!                and CNRS / University of Marseille, France
!                 (there are currently maNZ_IMAGE_color more authors!)
! (c) Princeton University and CNRS / University of Marseille, April 2014
!
! This software is a computer program whose purpose is to solve
! the two-dimensional viscoelastic anisotropic or poroelastic wave equation
! using a spectral-element method (SEM).
!
! This program is free software; you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation; either version 3 of the License, or
! (at your option) any later version.
!
! This program is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License along
! with this program; if not, write to the Free Software Foundation, Inc.,
! 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.
!
! The full text of the license is available in file "LICENSE".
!
!========================================================================

  subroutine write_wavefield_dumps()

! dumps the full wavefield (collected for all MPI ranks) to a single file

  use constants, only: IMAIN,SIZE_REAL,NGLLX,NGLLZ,OUTPUT_FILES

  use specfem_par, only: myrank,nglob,nspec, &
                         ibool,coord,P_SV,it,SIMULATION_TYPE, &
                         potential_acoustic,displ_elastic,displs_poroelastic, &
                         potential_dot_acoustic,veloc_elastic,velocs_poroelastic, &
                         potential_dot_dot_acoustic,accel_elastic,accels_poroelastic, &
                         NPROC

  use shared_parameters, only: imagetype_wavefield_dumps,use_binary_for_wavefield_dumps

  use specfem_par_movie, only: this_is_the_first_time_we_dump, &
                               mask_ibool, &
                               vector_field_display, &
                               dump_recv_counts, dump_send, dump_recv, dump_write, &
                               dump_gather, mask_duplicate, &
                               dump_duplicate_send, dump_duplicate_recv

  use specfem_par, only: ninterface, ibool_interfaces_ext_mesh

  implicit none

  !local variables
  integer :: ispec,iglob,icounter,nb_of_values_to_save
  integer :: ier
  ! name of wavefield snapshot file
  character(len=150) :: wavefield_file

  integer :: iproc              ! counter over MPI process
  integer :: gcounter           ! index counter for variable send/receive counts
  integer :: ii,jj,kk              ! Loop counters

  logical, dimension(:), allocatable :: dump_duplicate_gather

  integer :: dummy

#ifndef WITH_MPI
! To avoid warnings by the compiler about unused variables in case of a serial code.

  ! only needed for NPROC > 1 cases
  iproc = 0
  dump_recv_counts(:) = 0
  gcounter = 0
  ier = 0

  allocate(dump_gather(1,1))
  deallocate(dump_gather)

  allocate(mask_duplicate(1))
  deallocate(mask_duplicate)

  ! temporary
  allocate(dump_duplicate_gather(1))
  deallocate(dump_duplicate_gather)

  dummy = NPROC
#else
  dummy = 0
#endif


  if (myrank == 0) then
    write(IMAIN,*)
    write(IMAIN,*) 'Dumping the wave field to a file for time step ',it
    call flush_IMAIN()
  endif

  if (this_is_the_first_time_we_dump) then

    if (.not. allocated(mask_ibool)) allocate(mask_ibool(nglob))

    ! These has been allocated in prepare_timerun.F90
    dump_duplicate_send(:) = .false.
    dump_duplicate_recv(:) = .false.

    ! Loop over all elements and mask inner duplicate points.
    icounter = 0
    mask_ibool(:) = .false.
    do ispec = 1,nspec
      do jj = 1,NGLLZ
        do ii = 1,NGLLX
          iglob = ibool(ii,jj,ispec)
          if (.not. mask_ibool(iglob)) then
            icounter = icounter + 1
            mask_ibool(iglob) = .true.

            ! Storing directly in recv buffer for proc 0
            if (myrank == 0) then
              dump_recv(1,icounter) = coord(1,iglob)
              dump_recv(2,icounter) = coord(2,iglob)
              ! Loop through interfaces and if current node is marked as being on an interface, mark it as duplicate.
              do kk = 1, ninterface
                if (any(iglob == ibool_interfaces_ext_mesh(:,kk))) dump_duplicate_recv(icounter) = .true.
              enddo
            else
              ! Send data to main
              dump_send(1,icounter) = coord(1,iglob)
              dump_send(2,icounter) = coord(2,iglob)
              do kk = 1, ninterface
                if (any(iglob == ibool_interfaces_ext_mesh(:,kk))) dump_duplicate_send(icounter) = .true.
              enddo
            endif
          endif
        enddo
      enddo
    enddo

#ifdef WITH_MPI
    if (NPROC > 1) then
      if (myrank == 0) then
        ! main collects.
        ! Collect first receive counts to allocate gather array.
        dump_recv_counts(0) = icounter
        do iproc = 1, NPROC-1
          call recv_singlei(dump_recv_counts(iproc), iproc, 43 )
        enddo

        ! As this is first time, dump_gather is not yet allocated.
        allocate(dump_gather(2,sum(dump_recv_counts)))
        dump_gather(:,:) = 0.0

        ! temporary array
        allocate(dump_duplicate_gather(sum(dump_recv_counts)))
        dump_duplicate_gather(:) = .false.

        ! Start gathering with proc 0 data
        dump_gather(:,1:dump_recv_counts(0)) = dump_recv(:,1:dump_recv_counts(0))
        dump_duplicate_gather(1:dump_recv_counts(0)) = dump_duplicate_recv(1:dump_recv_counts(0))
        gcounter = dump_recv_counts(0)

        ! Collect from other process.
        do iproc = 1, NPROC-1
          call recv_dp(dump_recv(1,1),2*dump_recv_counts(iproc), iproc, 44 )

          dump_gather(:,gcounter+1:gcounter+dump_recv_counts(iproc)) = dump_recv(:,1:dump_recv_counts(iproc))

          call recv_l(dump_duplicate_recv(1),dump_recv_counts(iproc), iproc, 45 )

          dump_duplicate_gather(gcounter+1:gcounter+dump_recv_counts(iproc)) = dump_duplicate_recv(1:dump_recv_counts(iproc))
          ! Update index
          gcounter = gcounter + dump_recv_counts(iproc)
        enddo

        call mask_duplicates()

        ! As array mask_duplicate is now filled, this array is no longer needed.
        deallocate(dump_duplicate_gather)

        call mask_write_matrix()

      else
        ! sends to main
        call send_singlei(icounter, 0, 43 )
        call send_dp(dump_send(1,1), 2*icounter, 0, 44)
        call send_l(dump_duplicate_send(1), icounter, 0, 45)
      endif ! if (myrank == 0)

    else
      ! In this case, all data is located in dump_recv (as myrank = 0) as run in single process.
      ! Rather ineffecient to copy data into another variable just to write, but helas.
      ! As dump_write gets allocated in mask_write_matrix, which is not called in this case, the array must be allocated here.
      allocate(dump_write(2, size(dump_recv,2)))
      dump_write(:,:) = dump_recv(:,1:icounter)
    endif ! if (NPROC > 1)
#else
    ! Array must be allocated first time we dump.
    allocate(dump_write(2, icounter))
    dump_write = dump_recv(:,1:icounter)
#endif

    this_is_the_first_time_we_dump = .false.

    ! Proc 0 handles mesh coordinate file write. Done only first time we dump.
    if (myrank == 0) then
      call write_file_grid()
    endif

  endif ! if (this_is_the_first_time_we_dump)

  ! Prepare the requested data for dump.
  ! (stores values to array vector_field_display)
  if (imagetype_wavefield_dumps == 1) then
    if (myrank == 0) write(IMAIN,*) 'Dumping the displacement vector...'
    call compute_vector_whole_medium(potential_acoustic,displ_elastic,displs_poroelastic)

  else if (imagetype_wavefield_dumps == 2) then
    if (myrank == 0) write(IMAIN,*) 'Dumping the velocity vector...'
    call compute_vector_whole_medium(potential_dot_acoustic,veloc_elastic,velocs_poroelastic)

  else if (imagetype_wavefield_dumps == 3) then
    if (myrank == 0) write(IMAIN,*) 'Dumping the acceleration vector...'
    call compute_vector_whole_medium(potential_dot_dot_acoustic,accel_elastic,accels_poroelastic)

  else if (imagetype_wavefield_dumps == 4 .and. P_SV) then
    if (myrank == 0) write(IMAIN,*) 'Dumping the pressure field...'
    call compute_pressure_whole_medium(1)

  else if (imagetype_wavefield_dumps == 4 .and. .not. P_SV) then
    call exit_MPI(myrank,'cannot dump the pressure field for SH (membrane) waves')

  else
    call exit_MPI(myrank,'wrong type of flag for wavefield dumping')
  endif

  ! Copy the requested data to send arrays
  icounter = 0
  mask_ibool(:) = .false.
  do ispec = 1,nspec
    do jj = 1,NGLLZ
      do ii = 1,NGLLX
        iglob = ibool(ii,jj,ispec)
        if (.not. mask_ibool(iglob)) then
          icounter = icounter + 1
          mask_ibool(iglob) = .true.

          if (myrank == 0) then
            dump_recv(1,icounter) = vector_field_display(1,iglob)
            dump_recv(2,icounter) = vector_field_display(2,iglob)
          else
            dump_send(1,icounter) = vector_field_display(1,iglob)
            dump_send(2,icounter) = vector_field_display(2,iglob)
          endif

        endif
      enddo ! do ii
    enddo ! do jj
  enddo ! do ispec

#ifdef WITH_MPI
  if (NPROC > 1) then
    if (myrank == 0) then
      ! main collects
      ! Start gathering with proc 0 data
      dump_gather(:,1:dump_recv_counts(0)) = dump_recv(:,1:dump_recv_counts(0))
      gcounter = dump_recv_counts(0)
      ! The receiver counts dump_recv_counts has already been found and stored
      ! and these does not change from first to subsequent dumps.
      do iproc = 1, NPROC-1
        call recv_dp(dump_recv(1,1),2*dump_recv_counts(iproc), iproc, 43)
        dump_gather(:,gcounter+1:gcounter+dump_recv_counts(iproc)) = dump_recv(:,1:dump_recv_counts(iproc))
        gcounter = gcounter + dump_recv_counts(iproc)
      enddo

      ! Mask array mask_duplicate is generated first time we dump.
      call mask_write_matrix()

    else
      ! Send collected vector field to main
      call send_dp(dump_send(1,1), 2*icounter, 0, 43)
    endif ! if (myrank == 0)
  else
    dump_write(:,:) = dump_recv(:,1:icounter)
  endif ! if (NPROC > 1)
#else
  ! Array dump_write has already been allocated first time we dump.
  dump_write(:,:) = dump_recv(:,1:icounter)
#endif

  ! Proc 0 handles file write.
  if (myrank == 0) then
    call write_file_dump()
  endif

  ! user output
  if (myrank == 0) then
    write(IMAIN,*) 'Wave field dumped'
    call flush_IMAIN()
  endif

  call synchronize_all()

  return

  contains

    !
    ! ------------------------------------------------------------
    !

    subroutine write_file_grid()

    implicit none
    integer :: ii

    ! Open file handle
    if (use_binary_for_wavefield_dumps) then
      wavefield_file = 'OUTPUT_FILES/wavefield_grid_for_dumps.bin'
      open(unit=27,file=wavefield_file,form='unformatted',access='direct',status='replace', &
           action='write',recl=2*SIZE_REAL,iostat=ier)
      if (ier /= 0) stop 'Error opening file wavefield_grid_for_dumps,bin'
    else
      wavefield_file = 'OUTPUT_FILES/wavefield_grid_for_dumps.txt'
      open(unit=27,file=wavefield_file,status='replace',action='write',iostat=ier)
      if (ier /= 0) stop 'Error opening file wavefield_grid_for_dumps.txt'
    endif

    ! Write file content
    do ii = 1, size(dump_write,2)
      if (use_binary_for_wavefield_dumps) then
        write(27,rec=ii) sngl(dump_write(1,ii)), sngl(dump_write(2,ii))
      else
        write(27,'(2e16.6)') dump_write(1,ii), dump_write(2,ii)
      endif
    enddo

    ! Close file
    close(27)

    end subroutine write_file_grid

    !
    ! ------------------------------------------------------------
    !

    subroutine write_file_dump()

    implicit none
    integer :: ii

    ! Open file handle
    if (use_binary_for_wavefield_dumps) then
      if (P_SV .and. .not. imagetype_wavefield_dumps == 4) then
        nb_of_values_to_save = 2
      else
        nb_of_values_to_save = 1
      endif
      write(wavefield_file,"(a,i7.7,'_',i2.2,a)") trim(OUTPUT_FILES)//'wavefield',it,SIMULATION_TYPE,'.bin'
      open(unit=27,file=wavefield_file,form='unformatted',access='direct',status='replace', &
           action='write',recl=nb_of_values_to_save*SIZE_REAL,iostat=ier)
      if (ier /= 0) stop 'Error opening file wavefield**.bin'
    else
      write(wavefield_file,"(a,i7.7,'_',i2.2,a)") trim(OUTPUT_FILES)//'wavefield',it,SIMULATION_TYPE,'.txt'
      open(unit=27,file=wavefield_file,status='replace',action='write',iostat=ier)
      if (ier /= 0) stop 'Error opening file wavefield**.txt'
    endif

    ! Write file content
    do ii=1, size(dump_write, 2)

      if (use_binary_for_wavefield_dumps) then
        if (P_SV) then
          ! P-SV waves
          if (imagetype_wavefield_dumps == 4) then
            ! by convention we use the 2. component of the array to store the pressure above
            write(27,rec=ii) sngl(dump_write(2,ii))
          else
            write(27,rec=ii) sngl(dump_write(1,ii)), sngl(dump_write(2,ii))
          endif
        else
          ! SH case
          write(27,rec=ii) sngl(dump_write(1,ii))
        endif
      else
        if (P_SV) then
          ! P-SV waves
          if (imagetype_wavefield_dumps == 4) then
            ! by convention we use the 2. component of the array to store the pressure above
            write(27,*) sngl(dump_write(2,ii))
          else
            write(27,*) sngl(dump_write(1,ii)), sngl(dump_write(2,ii))
          endif
        else
          ! SH case
          write(27,*) sngl(dump_write(1,ii))
        endif
      endif
    enddo

    ! Close file
    close(27)

    end subroutine write_file_dump

    !
    ! ------------------------------------------------------------
    !
#ifdef WITH_MPI
    ! only MPI-version needed

    subroutine mask_duplicates()

    ! Points on MPI interfaces are gathered once per rank that holds them.
    ! Keep one copy of each (the one with the smallest gather index) and
    ! mask the others out of the dump.
    !
    ! The previous version handled one coordinate at a time and re-scanned
    ! the WHOLE gather array (every point of the mesh) for each one: cost
    ! (number of interface points) x (number of mesh points), which at
    ! NPROC = 24 on a ~1e7-point mesh stalled the first dump for well over
    ! 10 minutes with every rank spinning in MPI. Here only the flagged
    ! interface points are taken out, sorted by (x, z) with a heapsort, and
    ! the groups of identical coordinates are read off in one pass:
    ! cost ~ n log n in the number of interface points. The resulting
    ! mask is the same as before (same grouping by exact coordinate
    ! equality, same survivor per group).

    implicit none
    integer :: jj, nd, ngroup, jstart, jend, keep
    integer :: l, ir, i, j, itmp
    integer, dimension(:), allocatable :: idx
    logical :: lt

    ! This variable is only generated once
    allocate(mask_duplicate(size(dump_gather,2)))

    ! Initialise all elements to be included. Duplicate elements will later be set to false.
    mask_duplicate(:) = .true.

    nd = count(dump_duplicate_gather)
    ! Nothing to do then
    if (nd == 0) return

    ! Gather indices of the points flagged as lying on an interface (ascending)
    allocate(idx(nd))
    idx = pack([(jj, jj=1, size(dump_gather, 2))], dump_duplicate_gather)

    ! Heapsort idx by (x, z) of the points it points to (Numerical Recipes 'hpsort')
    if (nd > 1) then
      l = nd / 2 + 1
      ir = nd
      do
        if (l > 1) then
          l = l - 1
          itmp = idx(l)
        else
          itmp = idx(ir)
          idx(ir) = idx(1)
          ir = ir - 1
          if (ir == 1) then
            idx(1) = itmp
            exit
          endif
        endif
        i = l
        j = l + l
        do while (j <= ir)
          if (j < ir) then
            ! is key(idx(j)) < key(idx(j+1)) ?
            lt = dump_gather(1,idx(j)) < dump_gather(1,idx(j+1))
            if (.not. lt .and. dump_gather(1,idx(j)) == dump_gather(1,idx(j+1))) &
              lt = dump_gather(2,idx(j)) < dump_gather(2,idx(j+1))
            if (lt) j = j + 1
          endif
          ! is key(itmp) < key(idx(j)) ?
          lt = dump_gather(1,itmp) < dump_gather(1,idx(j))
          if (.not. lt .and. dump_gather(1,itmp) == dump_gather(1,idx(j))) &
            lt = dump_gather(2,itmp) < dump_gather(2,idx(j))
          if (lt) then
            idx(i) = idx(j)
            i = j
            j = j + j
          else
            j = ir + 1
          endif
        enddo
        idx(i) = itmp
      enddo
    endif

    ! Walk the sorted list: each run of identical (x, z) is one physical point.
    ! Keep its smallest gather index, mask out the rest.
    ngroup = 0
    jstart = 1
    do while (jstart <= nd)
      jend = jstart
      do while (jend < nd)
        if (dump_gather(1,idx(jend+1)) /= dump_gather(1,idx(jstart)) .or. &
            dump_gather(2,idx(jend+1)) /= dump_gather(2,idx(jstart))) exit
        jend = jend + 1
      enddo
      ngroup = ngroup + 1
      keep = minval(idx(jstart:jend))
      mask_duplicate(idx(jstart:jend)) = .false.
      mask_duplicate(keep) = .true.
      jstart = jend + 1
    enddo

    ! All flagged points handled (the caller deallocates this array next)
    dump_duplicate_gather(:) = .false.
    deallocate(idx)

    ! Final print out message (same count as the previous version printed)
    print *, ' Number of duplicates found: ', ngroup

    end subroutine mask_duplicates
#endif
    !
    ! ------------------------------------------------------------
    !

#ifdef WITH_MPI
    ! only MPI-version needed

    subroutine mask_write_matrix()

    ! Masks the gathered data to exclude duplicates and packs to the reduced size write arrays.

    implicit none

    if (.not. allocated(dump_write)) then
      allocate(dump_write(2,count(mask_duplicate)))
    endif

    dump_write = 0.0
    dump_write(1,:) = pack(dump_gather(1,:), mask_duplicate)
    dump_write(2,:) = pack(dump_gather(2,:), mask_duplicate)

    end subroutine mask_write_matrix
#endif

  end subroutine write_wavefield_dumps

