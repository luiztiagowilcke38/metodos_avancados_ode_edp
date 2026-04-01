! =============================================================
! nlse_strang.f90  —  Split-Step Fourier de Strang para NLSE
! i*psi_t = -psi_xx + V(x)*psi + g*|psi|^2*psi,  hbar=m=1
! Dado inicial: sóliton  psi_0 = A*sech(A*x),  A=1, g=-1
! Luiz Tiago Wilcke — Fortran Avançado, 2026
! =============================================================
module mod_nlse
  implicit none
  integer, parameter :: rk = selected_real_kind(15, 307)
  real(rk), parameter :: pi = 4._rk*atan(1._rk)

contains

  ! -----------------------------------------------------------
  ! DFT discreta forward/backward (para demo; usar FFTW em produção)
  ! -----------------------------------------------------------
  subroutine dftz_forward(psi, psihat, N)
    integer, intent(in) :: N
    complex(rk), intent(in)  :: psi(N)
    complex(rk), intent(out) :: psihat(N)
    integer :: k, j
    real(rk), parameter :: twopi = 2._rk*pi
    psihat = (0._rk, 0._rk)
    do k = 0, N-1
      do j = 0, N-1
        psihat(k+1) = psihat(k+1) + psi(j+1) &
            * cmplx(cos(twopi*real(j*k,rk)/N), -sin(twopi*real(j*k,rk)/N), kind=rk)
      end do
      psihat(k+1) = psihat(k+1) / N
    end do
  end subroutine

  subroutine dftz_backward(psihat, psi, N)
    integer, intent(in) :: N
    complex(rk), intent(in)  :: psihat(N)
    complex(rk), intent(out) :: psi(N)
    integer :: k, j
    real(rk), parameter :: twopi = 2._rk*pi
    complex(rk) :: s
    do j = 0, N-1
      s = (0._rk, 0._rk)
      do k = 0, N-1
        s = s + psihat(k+1) &
            * cmplx(cos(twopi*real(j*k,rk)/N), sin(twopi*real(j*k,rk)/N), kind=rk)
      end do
      psi(j+1) = s
    end do
  end subroutine

end module mod_nlse

! =============================================================
program main_nlse
  use mod_nlse
  implicit none

  integer, parameter :: N = 256        ! pontos de grade
  real(rk), parameter :: L = 20._rk   ! domínio [-L/2, L/2]
  real(rk), parameter :: A = 1._rk    ! amplitude do sóliton
  real(rk), parameter :: g = -1._rk   ! interação atrativa (foco)

  complex(rk) :: psi(N), psihat(N)
  real(rk)    :: x(N), k(N), dx, dt, t, tf
  complex(rk) :: phase_T(N), phase_V_half(N), phase_NL(N)
  real(rk)    :: V(N), norm0, norm_t
  real(rk)    :: kj
  integer     :: i, step

  ! === Malha espacial e números de onda ===
  dx = L / real(N, rk)
  do i = 1, N
    x(i) = -L/2._rk + (i-1)*dx
    ! Números de onda (convenção: 0..N/2-1, -N/2..-1)
    if (i <= N/2+1) then
      k(i) = 2._rk*pi*(i-1)/L
    else
      k(i) = 2._rk*pi*(i-1-N)/L
    end if
  end do

  ! === Potencial externo (aqui V=0) ===
  V = 0._rk

  ! === Dado inicial: psi_0 = A * sech(A*x) ===
  psi = cmplx(A / cosh(A*x), 0._rk, kind=rk)

  ! === Parâmetros temporais ===
  dt = 0.01_rk
  tf = 10._rk * pi / 2._rk  ! 10 períodos do sóliton T = pi/(2*A^2) = pi/2

  ! === Pré-calcular fases de propagação (constantes!) ===
  ! Fase cinética (Fourier): exp(-i * k^2 * dt)   [passo completo]
  do i = 1, N
    phase_T(i) = cmplx(cos(k(i)**2 * dt), -sin(k(i)**2 * dt), kind=rk)
  end do
  ! Fase cinética para meio passo (-i * k^2 * dt/2)
  do i = 1, N
    phase_V_half(i) = cmplx(cos(k(i)**2 * dt/2._rk), -sin(k(i)**2 * dt/2._rk), kind=rk)
  end do

  ! === Norma inicial ===
  norm0 = sum(real(psi * conjg(psi), rk)) * dx
  print '(A, F10.6)', 'Norma inicial ||psi||^2 = ', norm0

  ! === Saída do dado inicial ===
  open(10, file='nlse_t0.dat', status='replace')
  write(10,'(A)') '# x   Re(psi)   Im(psi)   |psi|^2'
  do i = 1, N
    write(10,'(4E16.8)') x(i), real(psi(i),rk), aimag(psi(i)), &
                          real(psi(i)*conjg(psi(i)), rk)
  end do
  close(10)

  ! ===========================================================
  ! === Loop split-step de Strang ===
  ! Passo completo: T_half -> V_full -> T_half
  !
  ! 1. Meio-passo cinético no espaço de Fourier:
  !    psihat -> psihat * exp(-i k^2 dt/2)
  !
  ! 2. Passo completo de potencial + não-linearidade no espaço real:
  !    psi -> psi * exp(-i (V + g|psi|^2) dt)
  !
  ! 3. Segundo meio-passo cinético (id. ao passo 1)
  ! ===========================================================
  t = 0._rk;  step = 0

  do while (t < tf)
    ! === Passo 1: meio-passo cinético ===
    call dftz_forward(psi, psihat, N)
    psihat = psihat * phase_V_half    ! exp(-i k^2 dt/2)
    call dftz_backward(psihat, psi, N)

    ! === Passo 2: potencial + não-linearidade (passo completo) ===
    ! Fase: exp(-i (V + g|psi|^2) * dt)
    do i = 1, N
      associate(phi => (V(i) + g*real(psi(i)*conjg(psi(i)),rk)) * dt)
        psi(i) = psi(i) * cmplx(cos(phi), -sin(phi), kind=rk)
      end associate
    end do

    ! === Passo 3: segundo meio-passo cinético ===
    call dftz_forward(psi, psihat, N)
    psihat = psihat * phase_V_half
    call dftz_backward(psihat, psi, N)

    t    = t + dt
    step = step + 1

    ! Verificação de conservação da norma
    if (mod(step, 100) == 0) then
      norm_t = sum(real(psi * conjg(psi), rk)) * dx
      print '(A,F7.3,A,E12.4)', ' t=', t, '  erro_norma=', abs(norm_t - norm0)/norm0
    end if
  end do

  ! === Saída final ===
  open(10, file='nlse_tf.dat', status='replace')
  write(10,'(A)') '# x   Re(psi)   Im(psi)   |psi|^2'
  do i = 1, N
    write(10,'(4E16.8)') x(i), real(psi(i),rk), aimag(psi(i)), &
                          real(psi(i)*conjg(psi(i)), rk)
  end do
  close(10)

  norm_t = sum(real(psi * conjg(psi), rk)) * dx
  print '(A,I0,A)', 'Strang Split-Step concluído: ', step, ' passos.'
  print '(A, E12.4)', 'Erro final na norma: ', abs(norm_t - norm0)/norm0
  print *, 'Resultados em: nlse_t0.dat, nlse_tf.dat'
end program main_nlse
