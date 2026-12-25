module adams_data
  implicit none
  integer :: ground_marker
  integer :: node_marker(21, 31, 2)
  real(8) :: offset(3, 21, 31, 2)
  real(8) :: tip_start(3, 2)
  real(8) :: kick(2), kick_time
  real(8) :: next_time = 0.0d0
  logical :: input_ready = .false.
end module adams_data


subroutine gfosub(id, time, par, npar, dflag, iflag, result)
  use uvlm_data
  use adams_data
  implicit none
  integer :: id, npar
  real(8) :: time, par(*), result(6)
  logical :: dflag, iflag
  integer :: i, j, w

  if (.not. input_ready) call read_input()

  if (iflag) then
    call read_wing_position(id)
  else if (.not. dflag .and. time >= next_time - 1.0d-6*dt) then
    call read_wing_position(id)
    call uvlm_step()
    call write_results(time)
    next_time = next_time + dt
  end if

  w = nint(par(1))
  i = nint(par(2))
  j = nint(par(3))

  result = 0.0d0
  if (iflag) return
  result(1:3) = force(:,i,j,w)
  if (time < kick_time .and. j == ns) result(3) = result(3) + kick(w)/nc
end subroutine gfosub


subroutine read_input()
  use uvlm_data
  use adams_data
  implicit none
  integer :: i, j, w

  open(10, file='uvlm_input.txt', status='old')
  read(10,*) n_wing, nc, ns, n_wake
  read(10,*) speed, density, dt
  read(10,*) core0, squire, viscosity
  read(10,*) kick(1), kick(2), kick_time
  read(10,*) ground_marker
  do w = 1, n_wing
    do j = 1, ns+1
      do i = 1, nc+1
        read(10,*) node_marker(i,j,w), offset(1,i,j,w), offset(2,i,j,w), offset(3,i,j,w)
      end do
    end do
  end do
  close(10)

  open(20, file='tip.txt', status='replace')
  open(30, file='wake.txt', status='replace')
  input_ready = .true.
end subroutine read_input


subroutine read_wing_position(id)
  use uvlm_data
  use adams_data
  implicit none
  integer :: id, i, j, w, n, ipar(3)
  real(8) :: state(3)
  logical :: errflg

  do w = 1, n_wing
    do j = 1, ns+1
      do i = 1, nc+1
        ipar(1) = node_marker(i,j,w)
        ipar(2) = ground_marker
        ipar(3) = ground_marker

        call sysary('TDISP', ipar, 3, state, n, errflg)
        call errmes(errflg, 'TDISP error in GFOSUB', id, 'STOP')
        node(:,i,j,w) = state + offset(:,i,j,w)

        call sysary('TVEL', ipar, 3, state, n, errflg)
        call errmes(errflg, 'TVEL error in GFOSUB', id, 'STOP')
        node_vel(:,i,j,w) = state
      end do
    end do
  end do
end subroutine read_wing_position


subroutine write_results(time)
  use uvlm_data
  use adams_data
  implicit none
  real(8) :: time
  integer :: j, k, w

  if (n_step == 1) tip_start(:,1:n_wing) = node(:,nc+1,ns+1,1:n_wing)
  write(20,'(3es16.7)') time, (1000.0d0*(node(3,nc+1,ns+1,w) - tip_start(3,w)), w = 1, n_wing)
  flush(20)

  if (mod(n_step, 100) == 0) then
    rewind(30)
    do w = 1, n_wing
      do j = 1, ns+1
        do k = 2, n_row+1
          write(30,'(3es16.7)') wake(1,k,j,w), wake(2,k,j,w), wake(3,k,j,w)
        end do
      end do
    end do
    flush(30)
  end if
end subroutine write_results
