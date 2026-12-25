module uvlm_data
  implicit none

  integer, parameter :: max_wing = 2
  integer, parameter :: max_nc = 20
  integer, parameter :: max_ns = 30
  integer, parameter :: max_wake = 200
  integer, parameter :: max_panel = max_wing * max_nc * max_ns
  real(8), parameter :: pi = 3.14159265358979d0

  integer :: n_wing, nc, ns, n_wake
  integer :: n_row = 0
  integer :: n_step = 0

  real(8) :: speed, density, dt
  real(8) :: core0, squire, viscosity

  real(8) :: node(3, max_nc+1, max_ns+1, max_wing)
  real(8) :: node_vel(3, max_nc+1, max_ns+1, max_wing)
  real(8) :: ring(3, max_nc+1, max_ns+1, max_wing)
  real(8) :: ring_vel(3, max_nc+1, max_ns+1, max_wing)
  real(8) :: point(3, max_nc, max_ns, max_wing)
  real(8) :: normal(3, max_nc, max_ns, max_wing)
  real(8) :: gam(max_nc, max_ns, max_wing) = 0.0d0
  real(8) :: gam_old(max_nc, max_ns, max_wing) = 0.0d0
  real(8) :: force(3, max_nc, max_ns, max_wing) = 0.0d0

  real(8) :: wake(3, max_wake+2, max_ns+1, max_wing)
  real(8) :: gam_wake(max_wake+1, max_ns, max_wing)
end module uvlm_data


subroutine uvlm_step()
  use uvlm_data
  implicit none

  call make_rings()
  call attach_wake()
  call solve_circulation()
  call compute_forces()
  call move_wake()
  n_step = n_step + 1
end subroutine uvlm_step


subroutine cross(a, b, c)
  implicit none
  real(8) :: a(3), b(3), c(3)

  c(1) = a(2)*b(3) - a(3)*b(2)
  c(2) = a(3)*b(1) - a(1)*b(3)
  c(3) = a(1)*b(2) - a(2)*b(1)
end subroutine cross


! Eq. (11)
subroutine vortex_line(p, a, b, g, rc, v)
  use uvlm_data, only: pi
  implicit none
  real(8) :: p(3), a(3), b(3), g, rc, v(3)
  real(8) :: r1(3), r2(3), c(3)
  real(8) :: d1, d2, length2, top, bottom

  r1 = p - a
  r2 = p - b
  call cross(r1, r2, c)

  d1 = sqrt(sum(r1*r1))
  d2 = sqrt(sum(r2*r2))
  length2 = sum((b - a)**2)

  top = (d1 + d2) * (d1*d2 - sum(r1*r2))
  bottom = d1*d2 * (sum(c*c) + length2*rc**2)

  if (bottom <= 1.0d-18*length2**3) then
    v = 0.0d0
  else
    v = g / (4.0d0*pi) * top / bottom * c
  end if
end subroutine vortex_line


subroutine vortex_ring(p, i, j, w, v)
  use uvlm_data
  implicit none
  real(8) :: p(3), v(3), dv(3)
  integer :: i, j, w

  v = 0.0d0
  call vortex_line(p, ring(:,i,j,w), ring(:,i,j+1,w), 1.0d0, 0.0d0, dv)
  v = v + dv
  call vortex_line(p, ring(:,i,j+1,w), ring(:,i+1,j+1,w), 1.0d0, 0.0d0, dv)
  v = v + dv
  call vortex_line(p, ring(:,i+1,j+1,w), ring(:,i+1,j,w), 1.0d0, 0.0d0, dv)
  v = v + dv
  call vortex_line(p, ring(:,i+1,j,w), ring(:,i,j,w), 1.0d0, 0.0d0, dv)
  v = v + dv
end subroutine vortex_ring


subroutine make_rings()
  use uvlm_data
  implicit none
  integer :: i, j, w
  real(8) :: d1(3), d2(3), c(3)

  do w = 1, n_wing
    do j = 1, ns+1
      do i = 1, nc
        ring(:,i,j,w) = node(:,i,j,w) + 0.25d0*(node(:,i+1,j,w) - node(:,i,j,w))
        ring_vel(:,i,j,w) = node_vel(:,i,j,w) + 0.25d0*(node_vel(:,i+1,j,w) - node_vel(:,i,j,w))
      end do
      ring(:,nc+1,j,w) = node(:,nc+1,j,w) + 0.25d0*(node(:,nc+1,j,w) - node(:,nc,j,w))
      ring_vel(:,nc+1,j,w) = node_vel(:,nc+1,j,w) + 0.25d0*(node_vel(:,nc+1,j,w) - node_vel(:,nc,j,w))
    end do

    do j = 1, ns
      do i = 1, nc
        point(:,i,j,w) = 0.25d0*(ring(:,i,j,w) + ring(:,i+1,j,w) + ring(:,i,j+1,w) + ring(:,i+1,j+1,w))
        d1 = ring(:,i+1,j+1,w) - ring(:,i,j,w)
        d2 = ring(:,i,j+1,w) - ring(:,i+1,j,w)
        call cross(d1, d2, c)
        normal(:,i,j,w) = c / sqrt(sum(c*c))
      end do
    end do
  end do
end subroutine make_rings


subroutine attach_wake()
  use uvlm_data
  implicit none
  integer :: j, w

  do w = 1, n_wing
    do j = 1, ns+1
      wake(:,1,j,w) = ring(:,nc+1,j,w)
    end do
  end do
end subroutine attach_wake


! Eq. (10)
subroutine core_radius(g, age, rc)
  use uvlm_data
  implicit none
  real(8) :: g, age, rc

  rc = core0 + sqrt(4.0d0*1.25643d0*(viscosity + squire*abs(g))*age)
end subroutine core_radius


subroutine wake_velocity(p, first_core, v)
  use uvlm_data
  implicit none
  real(8) :: p(3), first_core, v(3)
  real(8) :: dv(3), g, rc
  integer :: k, j, w

  v = 0.0d0
  if (n_row == 0) return

  do w = 1, n_wing
    do j = 1, ns
      do k = 1, n_row+1
        g = 0.0d0
        if (k <= n_row) g = g + gam_wake(k,j,w)
        if (k > 1) g = g - gam_wake(k-1,j,w)
        call core_radius(g, (k-1)*dt, rc)
        if (k == 1) rc = first_core
        call vortex_line(p, wake(:,k,j,w), wake(:,k,j+1,w), g, rc, dv)
        v = v + dv
      end do
    end do

    do j = 1, ns+1
      do k = 1, n_row
        g = 0.0d0
        if (j > 1) g = g + gam_wake(k,j-1,w)
        if (j <= ns) g = g - gam_wake(k,j,w)
        call core_radius(g, k*dt, rc)
        call vortex_line(p, wake(:,k,j,w), wake(:,k+1,j,w), g, rc, dv)
        v = v + dv
      end do
    end do
  end do
end subroutine wake_velocity


subroutine wing_velocity(p, rc, v)
  use uvlm_data
  implicit none
  real(8) :: p(3), rc, v(3)
  real(8) :: dv(3), g
  integer :: i, j, w

  v = 0.0d0
  do w = 1, n_wing
    do j = 1, ns
      do i = 1, nc+1
        g = 0.0d0
        if (i <= nc) g = g + gam(i,j,w)
        if (i > 1) g = g - gam(i-1,j,w)
        call vortex_line(p, ring(:,i,j,w), ring(:,i,j+1,w), g, rc, dv)
        v = v + dv
      end do
    end do

    do j = 1, ns+1
      do i = 1, nc
        g = 0.0d0
        if (j > 1) g = g + gam(i,j-1,w)
        if (j <= ns) g = g - gam(i,j,w)
        call vortex_line(p, ring(:,i,j,w), ring(:,i+1,j,w), g, rc, dv)
        v = v + dv
      end do
    end do
  end do
end subroutine wing_velocity


subroutine flow_velocity(i, j, w, v)
  use uvlm_data
  implicit none
  integer :: i, j, w
  real(8) :: v(3), v_wake(3), v_wing(3)

  call wake_velocity(point(:,i,j,w), 0.0d0, v_wake)
  v_wing = 0.25d0*(ring_vel(:,i,j,w) + ring_vel(:,i+1,j,w) + ring_vel(:,i,j+1,w) + ring_vel(:,i+1,j+1,w))
  v = v_wake - v_wing
  v(1) = v(1) + speed
end subroutine flow_velocity


! Eq. (7)
subroutine solve_circulation()
  use uvlm_data
  implicit none
  real(8), save :: b(max_panel, max_panel), rhs(max_panel), x(max_panel)
  real(8) :: v(3)
  integer :: i, j, w, ii, jj, ww, row, col, n

  n = n_wing*nc*ns
  gam_old = gam

  row = 0
  do w = 1, n_wing
    do j = 1, ns
      do i = 1, nc
        row = row + 1
        call flow_velocity(i, j, w, v)
        rhs(row) = -sum(v*normal(:,i,j,w))

        col = 0
        do ww = 1, n_wing
          do jj = 1, ns
            do ii = 1, nc
              col = col + 1
              call vortex_ring(point(:,i,j,w), ii, jj, ww, v)
              b(row,col) = sum(v*normal(:,i,j,w))
            end do
          end do
        end do
      end do
    end do
  end do

  call gauss(b, rhs, x, n, max_panel)

  row = 0
  do w = 1, n_wing
    do j = 1, ns
      do i = 1, nc
        row = row + 1
        gam(i,j,w) = x(row)
      end do
    end do
  end do
  if (n_step == 0) gam_old = gam
end subroutine solve_circulation


subroutine gauss(a, b, x, n, n_max)
  implicit none
  integer :: n, n_max
  real(8) :: a(n_max,n_max), b(n_max), x(n_max)
  real(8) :: factor, temp
  integer :: i, j, k, p

  do k = 1, n-1
    p = k
    do i = k+1, n
      if (abs(a(i,k)) > abs(a(p,k))) p = i
    end do
    if (p /= k) then
      do j = k, n
        temp = a(k,j)
        a(k,j) = a(p,j)
        a(p,j) = temp
      end do
      temp = b(k)
      b(k) = b(p)
      b(p) = temp
    end if

    do i = k+1, n
      a(i,k) = a(i,k) / a(k,k)
      b(i) = b(i) - a(i,k)*b(k)
    end do
    do j = k+1, n
      factor = a(k,j)
      do i = k+1, n
        a(i,j) = a(i,j) - a(i,k)*factor
      end do
    end do
  end do

  do i = n, 1, -1
    x(i) = b(i)
    do j = i+1, n
      x(i) = x(i) - a(i,j)*x(j)
    end do
    x(i) = x(i) / a(i,i)
  end do
end subroutine gauss


! Eq. (8)
subroutine compute_forces()
  use uvlm_data
  implicit none
  real(8) :: v(3), dv(3), chord_edge(3), span_edge(3), vorticity(3), c(3)
  real(8) :: g_left, g_right, dg_chord, dg_span, ring_area, area, dg_dt, pressure
  integer :: i, j, w

  do w = 1, n_wing
    do j = 1, ns
      do i = 1, nc
        call flow_velocity(i, j, w, v)
        call wing_velocity(point(:,i,j,w), 0.0d0, dv)
        v = v + dv

        chord_edge = 0.5d0*(ring(:,i+1,j,w) + ring(:,i+1,j+1,w) - ring(:,i,j,w) - ring(:,i,j+1,w))
        span_edge = 0.5d0*(ring(:,i,j+1,w) + ring(:,i+1,j+1,w) - ring(:,i,j,w) - ring(:,i+1,j,w))
        call cross(chord_edge, span_edge, c)
        ring_area = sqrt(sum(c*c))

        dg_chord = gam(i,j,w)
        if (i > 1) dg_chord = gam(i,j,w) - gam(i-1,j,w)

        g_left = 0.0d0
        g_right = 0.0d0
        if (j > 1) g_left = gam(i,j-1,w)
        if (j < ns) g_right = gam(i,j+1,w)
        dg_span = 0.5d0*(g_right - g_left)

        vorticity = (dg_chord*span_edge - dg_span*chord_edge) / ring_area
        dg_dt = (gam(i,j,w) - gam_old(i,j,w)) / dt

        call cross(v, vorticity, c)
        pressure = density*(sum(c*normal(:,i,j,w)) + dg_dt)

        call cross(node(:,i+1,j+1,w) - node(:,i,j,w), node(:,i,j+1,w) - node(:,i+1,j,w), c)
        area = 0.5d0*sqrt(sum(c*c))
        force(:,i,j,w) = pressure*area*normal(:,i,j,w)
      end do
    end do
  end do
end subroutine compute_forces


! Eq. (9)
subroutine move_wake()
  use uvlm_data
  implicit none
  real(8), save :: new_wake(3, max_wake+2, max_ns+1, max_wing)
  real(8) :: v1(3), v2(3)
  integer :: k, j, w

  do w = 1, n_wing
    do j = 1, ns+1
      do k = 1, n_row+1
        call wake_velocity(wake(:,k,j,w), core0, v1)
        call wing_velocity(wake(:,k,j,w), core0, v2)
        new_wake(:,k,j,w) = wake(:,k,j,w) + (v1 + v2)*dt
        new_wake(1,k,j,w) = new_wake(1,k,j,w) + speed*dt
      end do
    end do
  end do

  do w = 1, n_wing
    do k = n_row+1, 1, -1
      wake(:,k+1,1:ns+1,w) = new_wake(:,k,1:ns+1,w)
    end do
    do k = n_row, 1, -1
      gam_wake(k+1,1:ns,w) = gam_wake(k,1:ns,w)
    end do
    gam_wake(1,1:ns,w) = gam(nc,1:ns,w)
  end do

  n_row = min(n_row+1, n_wake)
end subroutine move_wake
