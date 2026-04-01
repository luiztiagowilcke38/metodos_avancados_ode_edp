! =============================================================
! abam4.f90  —  Integrador Adams-Bashforth 4 / Adams-Moulton 4 (PECE)
! Método: Predictor AB4 + Corrector AM4 para EDOs y'=f(t,y)
! Luiz Tiago Wilcke — Fortran Avançado, 2026
! =============================================================
module mod_abam4
  implicit none
  integer, parameter :: rk = selected_real_kind(15, 307)

contains

  ! -----------------------------------------------------------
  ! Avaliação do sistema — equação de Van der Pol (n=2)
  ! y(1) = x,  y(2) = x'
  ! x'' - eps*(1-x^2)*x' + x = 0
  ! -----------------------------------------------------------
  subroutine f_vanderpol(t, y, dy, eps)
    real(rk), intent(in)  :: t, y(2), eps
    real(rk), intent(out) :: dy(2)
    dy(1) =  y(2)
    dy(2) =  eps*(1._rk - y(1)**2)*y(2) - y(1)
  end subroutine

  ! -----------------------------------------------------------
  ! Arrancada com RK4 para produzir os primeiros 4 pontos
  ! necessários pelo método multistep
  ! -----------------------------------------------------------
  subroutine rk4_step(f_sub, t, y, h, eps, yout)
    procedure(f_vanderpol) :: f_sub
    real(rk), intent(in)  :: t, y(:), h, eps
    real(rk), intent(out) :: yout(size(y))
    integer :: n
    real(rk) :: k1(size(y)), k2(size(y)), k3(size(y)), k4(size(y))
    n = size(y)
    call f_sub(t,        y,              k1, eps)
    call f_sub(t+h/2._rk, y+h/2._rk*k1, k2, eps)
    call f_sub(t+h/2._rk, y+h/2._rk*k2, k3, eps)
    call f_sub(t+h,       y+h*k3,        k4, eps)
    yout = y + h/6._rk*(k1 + 2._rk*k2 + 2._rk*k3 + k4)
  end subroutine

  ! -----------------------------------------------------------
  ! Integrador principal PECE (AB4/AM4)
  ! Entrada: y0 = condição inicial (n), t0, tf, h, eps
  ! Saída  : t_out(:), y_out(:,:)
  ! -----------------------------------------------------------
  subroutine integrate_abam4(y0, t0, tf, h, eps)
    real(rk), intent(in) :: y0(:), t0, tf, h, eps
    integer :: n, nsteps, i
    real(rk), allocatable :: t(:), y(:,:), f_hist(:,:)
    real(rk) :: yp(size(y0)), fp(size(y0)), yc(size(y0))

    n     = size(y0)
    nsteps = int((tf - t0)/h) + 1

    allocate(t(nsteps), y(n, nsteps), f_hist(n, nsteps))

    ! --- Inicialização ---
    t(1) = t0
    y(:,1) = y0
    call f_vanderpol(t(1), y(:,1), f_hist(:,1), eps)

    ! Arrancada com RK4 para os 3 primeiros passos
    do i = 1, 3
      call rk4_step(f_vanderpol, t(i), y(:,i), h, eps, y(:,i+1))
      t(i+1) = t(i) + h
      call f_vanderpol(t(i+1), y(:,i+1), f_hist(:,i+1), eps)
    end do

    ! --- Loop principal: Adams-Bashforth 4 (Predictor) + Adams-Moulton 4 (Corrector) ---
    do i = 4, nsteps-1
      ! PREDICTOR: AB4
      ! y_{n+1}^P = y_n + h/24*(55f_n - 59f_{n-1} + 37f_{n-2} - 9f_{n-3})
      yp = y(:,i) + (h/24._rk) * ( 55._rk*f_hist(:,i)   &
                                  - 59._rk*f_hist(:,i-1) &
                                  + 37._rk*f_hist(:,i-2) &
                                  -  9._rk*f_hist(:,i-3) )

      ! EVALUATE: avaliar f no preditor
      call f_vanderpol(t(i)+h, yp, fp, eps)

      ! CORRECTOR: AM4
      ! y_{n+1} = y_n + h/24*(9f_{n+1}^P + 19f_n - 5f_{n-1} + f_{n-2})
      yc = y(:,i) + (h/24._rk) * (  9._rk*fp            &
                                  + 19._rk*f_hist(:,i)   &
                                  -  5._rk*f_hist(:,i-1) &
                                  +  1._rk*f_hist(:,i-2) )

      ! Armazenar resultado
      t(i+1)      = t(i) + h
      y(:,i+1)    = yc
      call f_vanderpol(t(i+1), y(:,i+1), f_hist(:,i+1), eps)
    end do

    ! --- Saída ---
    open(unit=10, file='resultado_abam4.dat', status='replace')
    write(10,'(A)') '# t   x(t)   x_dot(t)'
    do i = 1, nsteps
      write(10,'(3E18.9)') t(i), y(1,i), y(2,i)
    end do
    close(10)

    print '(A, E12.4, A, E12.4)', &
      'AB4/AM4: t_final=', t(nsteps), '  x_final=', y(1,nsteps)
    deallocate(t, y, f_hist)
  end subroutine

end module mod_abam4

! =============================================================
! Programa principal
! =============================================================
program main_abam4
  use mod_abam4
  implicit none
  real(rk) :: y0(2)
  real(rk), parameter :: eps = 0.1_rk   ! Van der Pol: suave

  y0 = [2._rk, 0._rk]  ! x(0)=2, x'(0)=0

  print *, 'Integrando Van der Pol com AB4/AM4...'
  call integrate_abam4(y0, t0=0._rk, tf=100._rk, h=0.01_rk, eps=eps)
  print *, 'Resultado em: resultado_abam4.dat'
end program main_abam4
