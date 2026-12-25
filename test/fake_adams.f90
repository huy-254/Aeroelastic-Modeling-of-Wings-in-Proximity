module fake_data
  implicit none
  integer, parameter :: max_node = 5000, max_mode = 20
  integer :: n_mode, n_node
  integer :: marker_wing(9999), marker_node(9999)
  real(8) :: freq(max_mode), phi(max_mode, max_node), home(3, 9999)
  real(8) :: axis(3)
  real(8) :: q(max_mode, 2) = 0.0d0, qd(max_mode, 2) = 0.0d0
end module fake_data


program fake_adams
  use fake_data
  implicit none
  integer :: n_marker, n_force, i, m, w, step, n_step, id
  integer :: panel(3, 1000), force_marker(1000)
  real(8) :: par(3), result(6), f(max_mode, 2), om, a, b, time, dt, t_end, dihedral

  open(1, file='modes.txt', status='old')
  read(1,*) n_mode, n_node
  read(1,*) freq(1:n_mode)
  do i = 1, n_node
    read(1,*) phi(1:n_mode, i)
  end do
  close(1)

  open(1, file='fake_input.txt', status='old')
  read(1,*) dt, t_end, dihedral
  read(1,*) n_marker
  do i = 1, n_marker
    read(1,*) id, marker_wing(id), marker_node(id), home(:,id)
  end do
  read(1,*) n_force
  do i = 1, n_force
    read(1,*) force_marker(i), panel(:,i)
  end do
  close(1)
  axis = (/ 0.0d0, -sin(dihedral), cos(dihedral) /)

  do i = 1, n_force
    par = panel(:,i)
    call gfosub(i, 0.0d0, par, 3, .false., .true., result)
  end do

  n_step = nint(t_end/dt)
  do step = 0, n_step
    time = step*dt
    f = 0.0d0
    do i = 1, n_force
      par = panel(:,i)
      call gfosub(i, time, par, 3, .false., .false., result)
      id = force_marker(i)
      w = marker_wing(id)
      do m = 1, n_mode
        f(m,w) = f(m,w) + phi(m,marker_node(id))*sum(result(1:3)*axis)
      end do
    end do

    do w = 1, 2
      do m = 1, n_mode
        om = 2.0d0*3.14159265358979d0*freq(m)
        a = q(m,w) - f(m,w)/om**2
        b = qd(m,w)/om
        q(m,w) = f(m,w)/om**2 + a*cos(om*dt) + b*sin(om*dt)
        qd(m,w) = -a*om*sin(om*dt) + b*om*cos(om*dt)
      end do
    end do
  end do
end program fake_adams


subroutine sysary(name, ipar, npar, state, n, errflg)
  use fake_data
  implicit none
  character(*) :: name
  integer :: npar, ipar(npar), n, id, w, k
  real(8) :: state(3)
  logical :: errflg

  id = ipar(1)
  w = marker_wing(id)
  k = marker_node(id)
  if (name == 'TDISP') state = home(:,id) + sum(phi(1:n_mode,k)*q(1:n_mode,w))*axis
  if (name == 'TVEL') state = sum(phi(1:n_mode,k)*qd(1:n_mode,w))*axis
  n = 3
  errflg = .false.
end subroutine sysary


subroutine errmes(errflg, message, id, stop_flag)
  implicit none
  logical :: errflg
  character(*) :: message, stop_flag
  integer :: id

  if (errflg) then
    print *, message, id
    stop
  end if
end subroutine errmes
