! =============================================================
! stiff_ode.f90  —  BDF2 com Newton + Rosenbrock ROS2
! Resolução das equações de Robertson (exemplo de rigidez extrema)
! Luiz Tiago Wilcke — Fortran Avançado, 2026
! =============================================================
module mod_stiff
  implicit none
  integer, parameter :: rk = selected_real_kind(15, 307)
  ! Parâmetros de Robertson
  real(rk), parameter :: k1 = 4.0e-2_rk
  real(rk), parameter :: k2 = 3.0e7_rk
  real(rk), parameter :: k3 = 1.0e4_rk

contains

  ! --- RHS do sistema de Robertson (equações 1-3 do capítulo) ---
  subroutine robertson(t, y, f)
    real(rk), intent(in)  :: t, y(3)
    real(rk), intent(out) :: f(3)
    f(1) = -k1*y(1) + k3*y(2)*y(3)
    f(2) =  k1*y(1) - k3*y(2)*y(3) - k2*y(2)**2
    f(3) =  k2*y(2)**2
  end subroutine

  ! --- Jacobiana analítica (3x3) ---
  subroutine jacobiana(t, y, J)
    real(rk), intent(in)  :: t, y(3)
    real(rk), intent(out) :: J(3,3)
    J      = 0._rk
    J(1,1) = -k1;          J(1,2) = k3*y(3);         J(1,3) = k3*y(2)
    J(2,1) =  k1;          J(2,2) = -k3*y(3) - 2._rk*k2*y(2); J(2,3) = -k3*y(2)
    J(3,1) =  0._rk;       J(3,2) = 2._rk*k2*y(2);   J(3,3) = 0._rk
  end subroutine

  ! --- Solver de sistema linear 3x3 via eliminação de Gauss ---
  subroutine solve_3x3(A, b, x)
    real(rk), intent(in)    :: A(3,3), b(3)
    real(rk), intent(out)   :: x(3)
    real(rk) :: M(3,3), rhs(3), fac
    integer  :: i, j, k
    M = A;  rhs = b
    do k = 1, 2
      do i = k+1, 3
        fac = M(i,k)/M(k,k)
        M(i,k:3)  = M(i,k:3)  - fac*M(k,k:3)
        rhs(i)    = rhs(i)    - fac*rhs(k)
      end do
    end do
    do i = 3, 1, -1
      x(i) = (rhs(i) - dot_product(M(i,i+1:3), x(i+1:3))) / M(i,i)
    end do
  end subroutine

  ! =============================================================
  ! BDF2: 3y_{n+1} - 4y_n + y_{n-1} = 2h*f(t_{n+1}, y_{n+1})
  ! Resolvido por iteração de Newton
  ! =============================================================
  subroutine bdf2_step(t, y_n, y_n1, h, y_new)
    real(rk), intent(in)  :: t, y_n(3), y_n1(3), h
    real(rk), intent(out) :: y_new(3)
    real(rk) :: y(3), fv(3), J(3,3), G(3,3), res(3), dy(3), Id(3,3)
    integer  :: iter
    integer, parameter :: max_iter = 50
    real(rk), parameter :: tol = 1.e-10_rk

    ! Identidade
    Id = 0._rk;  Id(1,1)=1._rk;  Id(2,2)=1._rk;  Id(3,3)=1._rk

    ! Chute inicial: extrapolação linear
    y = 2._rk*y_n - y_n1

    do iter = 1, max_iter
      call robertson(t+h, y, fv)
      ! Resíduo: r = 3y - 4y_n + y_{n-1} - 2h*f
      res = 3._rk*y - 4._rk*y_n + y_n1 - 2._rk*h*fv

      if (maxval(abs(res)) < tol) exit

      ! G = dres/dy = 3I - 2h*J
      call jacobiana(t+h, y, J)
      G = 3._rk*Id - 2._rk*h*J

      call solve_3x3(G, res, dy)
      y = y - dy
    end do
    y_new = y
  end subroutine

  ! =============================================================
  ! Rosenbrock ROS2 (semi-implícito, ordem 2, A-estável)
  ! (I - gamma*h*J)*k1 = h*f(y_n)
  ! (I - gamma*h*J)*k2 = h*f(y_n + k1) - c21*k1
  ! y_{n+1} = y_n + m1*k1 + m2*k2
  ! =============================================================
  subroutine ros2_step(t, y, h, y_new)
    real(rk), intent(in)  :: t, y(3), h
    real(rk), intent(out) :: y_new(3)
    real(rk) :: J(3,3), G(3,3), Id(3,3)
    real(rk) :: f0(3), f1(3), k1(3), k2(3), rhs(3)
    ! Coeficientes ROS2 canônicos
    real(rk), parameter :: gamma = 1._rk + 1._rk/sqrt(2._rk)
    real(rk), parameter :: c21   = -2._rk*gamma
    real(rk), parameter :: m1    = 3._rk/(2._rk*gamma)
    real(rk), parameter :: m2    = 1._rk/(2._rk*gamma)

    Id = 0._rk;  Id(1,1)=1._rk;  Id(2,2)=1._rk;  Id(3,3)=1._rk

    call jacobiana(t, y, J)
    G = Id - gamma*h*J          ! (I - γhJ) — fatorado uma vez só

    ! Estágio k1
    call robertson(t, y, f0)
    rhs = h*f0
    call solve_3x3(G, rhs, k1)

    ! Estágio k2
    call robertson(t+h, y+k1, f1)
    rhs = h*f1 - c21*k1
    call solve_3x3(G, rhs, k2)

    y_new = y + m1*k1 + m2*k2
  end subroutine

end module mod_stiff

! =============================================================
! Programa principal — integra Robertson com BDF2 e com ROS2
! =============================================================
program main_stiff
  use mod_stiff
  implicit none
  real(rk) :: y(3), yn1(3), ytmp(3)
  real(rk) :: t, h, tf
  integer  :: step
  real(rk) :: y0(3) = [1._rk, 0._rk, 0._rk]

  ! ---------------------------------------------------
  ! BDF2
  ! ---------------------------------------------------
  print *, '=== BDF2 para equações de Robertson ==='
  y   = y0
  tf  = 1.0e11_rk
  h   = 1.0e-5_rk
  t   = 0._rk
  yn1 = y0

  ! Primeiro passo com ROS2 (só temos 1 ponto histórico)
  call ros2_step(t, y, h, ytmp)
  yn1 = y
  y   = ytmp
  t   = t + h;  step = 1

  do while (t < tf)
    ! Aumenta h progressivamente (controle manual simples)
    h = min(h*1.5_rk, tf-t, 1.e3_rk)
    call bdf2_step(t, y, yn1, h, ytmp)
    yn1 = y
    y   = ytmp
    t   = t + h
    step = step + 1
    if (mod(step,100)==0) print '(A,E10.3,3E14.6)', ' t=',t, y
  end do
  write(*,'(A,I0,A)') 'BDF2 concluido em ', step, ' passos.'
  write(*,'(A,3E14.6)') 'y_final = ', y

  ! ---------------------------------------------------
  ! ROS2
  ! ---------------------------------------------------
  print *, '=== Rosenbrock ROS2 para equações de Robertson ==='
  y = y0;  t = 0._rk;  h = 1.e-5_rk;  step = 0

  do while (t < tf)
    h = min(h*1.5_rk, tf-t, 1.e3_rk)
    call ros2_step(t, y, h, ytmp)
    y = ytmp;  t = t + h;  step = step + 1
  end do
  write(*,'(A,I0,A)') 'ROS2 concluido em ', step, ' passos.'
  write(*,'(A,3E14.6)') 'y_final = ', y
end program main_stiff
