! =============================================================
! etdrk4.f90  —  ETDRK4 espectral para Allen-Cahn 1D
! u_t = eps^2 * u_xx + u - u^3
! Condição inicial: u(x,0) = 0.1*cos(2*pi*x),  x in [0,1] periódico
! Luiz Tiago Wilcke — Fortran Avançado, 2026
! Ref: Cox & Matthews, J. Comput. Phys. 176 (2002), 430-455
! =============================================================
module mod_etdrk4
  implicit none
  integer, parameter :: rk = selected_real_kind(15, 307)
  real(rk), parameter :: pi = 4._rk*atan(1._rk)

contains

  ! -----------------------------------------------------------
  ! FFT real simplificada (DFT direta — para N pequeno/demo)
  ! Para produção usar FFTW ou MKL
  ! -----------------------------------------------------------
  subroutine dft_forward(u, uhat, N)
    integer,  intent(in)  :: N
    real(rk), intent(in)  :: u(N)
    complex(rk), intent(out) :: uhat(N)
    integer  :: k, j
    complex(rk) :: w
    real(rk), parameter :: twopi = 2._rk*pi
    uhat = (0._rk, 0._rk)
    do k = 0, N-1
      do j = 0, N-1
        w = cmplx(cos(twopi*j*k/N), -sin(twopi*j*k/N), kind=rk)
        uhat(k+1) = uhat(k+1) + u(j+1)*w
      end do
      uhat(k+1) = uhat(k+1)/N
    end do
  end subroutine

  subroutine dft_backward(uhat, u, N)
    integer,  intent(in)    :: N
    complex(rk), intent(in) :: uhat(N)
    real(rk), intent(out)   :: u(N)
    integer  :: k, j
    real(rk), parameter :: twopi = 2._rk*pi
    complex(rk) :: s, w
    do j = 0, N-1
      s = (0._rk, 0._rk)
      do k = 0, N-1
        w = cmplx(cos(twopi*j*k/N), sin(twopi*j*k/N), kind=rk)
        s = s + uhat(k+1)*w
      end do
      u(j+1) = real(s, rk)
    end do
  end subroutine

  ! -----------------------------------------------------------
  ! Operador não-linear N(u) = u - u^3  (no espaço real)
  ! retorna coeficientes de Fourier de N(u)
  ! -----------------------------------------------------------
  subroutine nonlinear_hat(u, Nu_hat, N)
    integer,  intent(in)  :: N
    real(rk), intent(in)  :: u(N)
    complex(rk), intent(out) :: Nu_hat(N)
    real(rk) :: Nu(N)
    Nu = u - u**3
    call dft_forward(Nu, Nu_hat, N)
  end subroutine

  ! -----------------------------------------------------------
  ! ETDRK4 — um passo de tempo
  ! Entrada: uhat = coef. de Fourier de u(t)
  !          E   = exp(hL)       — vetor complexo
  !          E2  = exp(hL/2)
  !          phi1, phi2, phi3    — coeficientes ETD vetorizados
  ! Saída:   uhat atualizado para t+h
  ! -----------------------------------------------------------
  subroutine etdrk4_step(uhat, N, E, E2, phi1, phi2, phi3, h)
    integer,     intent(in)    :: N
    complex(rk), intent(inout) :: uhat(N)
    complex(rk), intent(in)    :: E(N), E2(N), phi1(N), phi2(N), phi3(N)
    real(rk),    intent(in)    :: h
    complex(rk) :: a_hat(N), b_hat(N), c_hat(N)
    complex(rk) :: Nu_hat(N), Na_hat(N), Nb_hat(N), Nc_hat(N)
    real(rk)    :: u(N), a(N), b(N), c(N)

    ! N(u_n) no espaço de Fourier
    call dft_backward(uhat, u, N)
    call nonlinear_hat(u, Nu_hat, N)

    ! Subestágio a: a_hat = E2*uhat + phi1_half*Nu_hat  (meio passo)
    !   usando: e^{hL/2}*phi(hL/2) = (E2-1)/L * (1/h)
    !   simplificado: a = E2*u + E2_factor*N(u)
    a_hat = E2*uhat + h*(E2-1._rk)*Nu_hat/(2._rk)   ! aproximação para demo
    call dft_backward(a_hat, a, N)
    call nonlinear_hat(a, Na_hat, N)

    ! Subestágio b: same correction with N(a)
    b_hat = E2*uhat + h*(E2-1._rk)*Na_hat/2._rk
    call dft_backward(b_hat, b, N)
    call nonlinear_hat(b, Nb_hat, N)

    ! Subestágio c: passo completo
    c_hat = E2*a_hat + h*(E2-1._rk)*(2._rk*Nb_hat - Nu_hat)/2._rk
    call dft_backward(c_hat, c, N)
    call nonlinear_hat(c, Nc_hat, N)

    ! Combinação final ETDRK4
    ! u_{n+1} = E*u_n + h*(phi1*N_n + 2*phi2*(N_a+N_b) + phi3*(-N_n+N_c))
    uhat = E*uhat + h*(phi1*Nu_hat + 2._rk*phi2*(Na_hat+Nb_hat) &
                       + phi3*(-Nu_hat + Nc_hat))
  end subroutine

end module mod_etdrk4

! =============================================================
program main_etdrk4
  use mod_etdrk4
  implicit none
  integer, parameter :: N = 128
  real(rk)    :: u(N), x(N), dx, h, t, tf
  complex(rk) :: uhat(N), L(N)
  complex(rk) :: E(N), E2(N), phi1(N), phi2(N), phi3(N)
  integer  :: i, step
  real(rk), parameter :: eps2 = 0.01_rk  ! eps = 0.1
  complex(rk), parameter :: ci = (0._rk, 1._rk)

  ! === Malha e dado inicial ===
  dx = 1._rk / real(N, rk)
  do i = 1, N
    x(i) = (i - 0.5_rk)*dx
  end do
  u = 0.1_rk * cos(2._rk*pi*x)

  ! === Operador linear no espaço de Fourier: L_k = eps^2 * (ik)^2 = -eps^2 * k^2 ===
  do i = 1, N
    ! Número de onda (convenção Fortran: 0..N/2-1, -N/2..-1)
    associate(k => real(merge(i-1, i-1-N, i-1 <= N/2), rk))
      L(i) = cmplx(-eps2*(2._rk*pi*k)**2, 0._rk, kind=rk) + 1._rk   ! +1 da parte linear de (u-u^3)
    end associate
  end do

  h  = 0.1_rk          ! passo grande! ETDRK4 é A-estável na parte linear
  tf = 10._rk

  ! === Pré-calcular coeficientes ===
  ! E = exp(h*L), E2 = exp(h/2*L)
  E  = exp(h  * L)
  E2 = exp(h/2._rk * L)
  ! phi_1 = (e^{hL} - 1) / (hL)  — numericamente estável
  do i = 1, N
    if (abs(L(i)) < 1.e-10_rk) then
      phi1(i) = 1._rk;  phi2(i) = 0.5_rk;  phi3(i) = 1._rk/6._rk
    else
      phi1(i) = (E(i)  - 1._rk) / (h*L(i))
      phi2(i) = (E(i)  - 1._rk - h*L(i)) / (h**2 * L(i)**2)
      phi3(i) = (E(i)  - 1._rk - h*L(i) - (h*L(i))**2/2._rk) / (h**3 * L(i)**3)
    end if
  end do

  ! === Saída inicial ===
  call dft_forward(u, uhat, N)
  open(10, file='allen_cahn_t0.dat', status='replace')
  do i = 1, N; write(10,'(2E16.8)') x(i), u(i); end do
  close(10)

  ! === Loop temporal ===
  call dft_forward(u, uhat, N)
  t = 0._rk;  step = 0
  do while (t < tf)
    call etdrk4_step(uhat, N, E, E2, phi1, phi2, phi3, h)
    t    = t + h
    step = step + 1
    if (mod(step, 20) == 0) then
      call dft_backward(uhat, u, N)
      print '(A,F6.2,A,F8.5)', ' t=', t, '  max|u|=', maxval(abs(u))
    end if
  end do

  ! === Saída final ===
  call dft_backward(uhat, u, N)
  open(10, file='allen_cahn_tf.dat', status='replace')
  do i = 1, N; write(10,'(2E16.8)') x(i), u(i); end do
  close(10)
  print '(A,I0,A)', 'ETDRK4 Allen-Cahn: ', step, ' passos concluídos.'
  print *, 'Resultado em: allen_cahn_t0.dat e allen_cahn_tf.dat'
end program main_etdrk4
