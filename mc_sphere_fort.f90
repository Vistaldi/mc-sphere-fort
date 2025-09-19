!******************************Neutron Parameters*******************************
module NeutrParam
  integer(4) :: grp
  real(8) :: xsrc, x0, xc, wx0, wx1
  real(8) :: ysrc, y0, yc, wy0, wy1
  real(8) :: zsrc, z0, zc, wz0, wz1
  real(8) :: f0, f1
  real(8) :: cos_f0, cos_f1, cos_t0, cos_t1
  real(8) :: sin_f0, sin_f1, sin_t0, sin_t1
  real(8) :: wgt, wgt0(51), lam
end module NeutrParam
!*********************************Nuclear Data**********************************
module NucDat
  integer(4) :: eng_el, eng_h, eng_in
  integer(4) :: n_grp
  parameter(n_grp = 51)
  !*****************************Elastic Interaction*****************************
  real(8) :: mu_el(n_grp, 6, 5), p_mu_el(n_grp, 6, 5)
  !****************************Inelastic Interaction****************************
  real(8) :: sig_t(n_grp)
  real(8) :: p_h(n_grp), p_su_h(n_grp)
  real(8) :: p_su(n_grp)
  real(8) :: p_el(n_grp), p_in(n_grp), p_mul(n_grp)
  real(8) :: p_eng_el(n_grp, 6)
  real(8) :: p_mu_in(n_grp, 52)
  real(8) ::  mu_in(n_grp, 52)
  !****************************Interaction in Hydrogen**************************
  real(8) :: p_eng_h(n_grp, 52)
  real(8) :: mu_h(n_grp, n_grp, 33)
end module NucDat
!*******************************************************************************
program sphere
  use ProgressUtils, only: show_progress
  use NeutrParam
  use NucDat
  implicit none
  external :: simulate_collision
  ! Variables
  character file_mu_el*255,file_data*255
  integer(4) :: cyc, his, n_his, n_cyc
  ! Neutron Transport
  real(4) :: rnd
  real(8) :: pi, pi2
  real(8) :: r_sph, r_inn_det, th_det, cff, dr_s, dr_d, dis_cel_bou, dis_det_bou
  real(8) :: dscr_cel, dscr_det, sec_sol
  real(8) :: vol_cel(3), pat_len(3), flux(3, n_grp), flx_m(3, n_grp)
  real(8) :: st_dev(3, n_grp)
  real(8), allocatable :: flx_cyc(:, :, :)
  ! 0 - Lab Frame or Init
  ! 1 - COM Frame
  ! Body of sphere
  !*****************************************************************************
  open(1, file = 'input.txt', status = 'old')
  read(1, *) n_his
  read(1, *) n_cyc
  read(1, *) xsrc, ysrc, zsrc
  read(1, *) xc, yc, zc
  read(1, *) r_sph
  read(1, *) th_det
  read(1, *) file_mu_el
  read(1, *) file_data
  do grp = 1, n_grp
    read(1, *) wgt0(grp)
  end do
  close(1)
  !******************************Data Libraries*********************************
  open(2, file = './libs/' // trim(file_mu_el) // '.txt', status = 'old')
  do grp = 1, n_grp
    do eng_el = 1, 6
      read(2, *) mu_el(grp, eng_el, 1:5), p_mu_el(grp, eng_el, 1:5)
    end do
  end do
  close(2)
  open(3, file = './libs/' // trim(file_data) // '.txt', status = 'old')
  do grp = 1, n_grp
    read(3, *) sig_t(grp)
  end do
  read(3, *)
  do grp = 1, n_grp
    read(3, *) p_h(grp), p_su_h(grp)
  end do
  read(3, *)
  do grp = 1, n_grp
    read(3, *) p_su(grp)
  end do
  read(3, *)
  do grp = 1, n_grp
    read(3, *) p_el(grp), p_in(grp), p_mul(grp)
  end do
  read(3, *)
  do grp = 1, n_grp
    read(3, *) p_eng_el(grp, 1:6)
  end do
  read(3, *)
  do grp = 1, n_grp
    read(3, *) p_mu_in(grp, 1:52)
  end do
  read (3, *)
  do grp = 1, n_grp
    read(3, *) mu_in(grp, 1:52)
  end do
  close(3)
  open(4, file = './libs/energy_reduction_H.txt', status = 'old')
  do grp = 1, n_grp
    read(4, *) p_eng_h(grp, 1:52)
  end do
  close(4)
  open(5, file = './libs/scattering_angle_cosine_H.txt', status = 'old')
  do eng_h = 1, n_grp
    do grp = 1, 52 - eng_h
      read(5, *) mu_h(grp, eng_h, 1:33)
    end do
  end do
  close(5)
  !*****************************************************************************
  allocate(flx_cyc(3, n_grp, n_cyc))
  !*****************************************************************************
  pi = dacos(-1.0d0)
  pi2 = 2.0d0 * pi
  r_inn_det = r_sph - th_det
  !*****************************************************************************
  vol_cel(1) = 4.0d0 / 3.0d0 * pi * r_inn_det * r_inn_det * r_inn_det
  vol_cel(3) = 4.0d0 / 3.0d0 * pi * r_sph * r_sph * r_sph
  vol_cel(2) = vol_cel(3) - vol_cel(1)
  do cyc = 1, n_cyc
    call show_progress(cyc, n_cyc)
    flux = 0.0
    do his = 1, n_his
      x0 = xsrc; y0 = ysrc; z0 = zsrc
      cos_t0 = 2.0d0 * rnd() - 1.0d0
      sin_t0 = dsqrt(1.0d0 - cos_t0 * cos_t0)
      !t0 = dacos(cos_t0)
      f0 = pi2 * rnd()
      cos_f0 = dcos(f0)
      sin_f0 = dsin(f0)
      wx0 = sin_t0 * cos_f0
      wy0 = sin_t0 * sin_f0
      wz0 = cos_t0
      grp = 1 + int(51.0 * rnd())
      wgt = wgt0(grp)
      do
        lam = - alog(rnd()) / sig_t(grp)
        cff = (x0 - xc) * wx0 + (y0 - yc) * wy0 + (z0 - zc) * wz0
        dr_s = r_sph * r_sph - (x0 - xc) * (x0 - xc) - (y0 - yc) * (y0 - yc) - (z0 - zc) * (z0 - zc)
        dscr_cel = cff * cff + dr_s
        dis_cel_bou = - cff + dsqrt(dscr_cel)
        dr_d = dr_s - r_sph * r_sph + r_inn_det * r_inn_det
        dscr_det = cff * cff + dr_d
        if(dr_d > 0.0) then
          dis_det_bou = - cff + dsqrt(dscr_det)
          if(lam > dis_cel_bou) then
            pat_len(1) = dis_det_bou
            pat_len(2) = dis_cel_bou - dis_det_bou
            pat_len(3) = dis_cel_bou
          else
            if(lam > dis_det_bou) then
              pat_len(1) = dis_det_bou
              pat_len(2) = lam - dis_det_bou
              pat_len(3) = lam
            else
              pat_len(1) = lam
              pat_len(2) = 0.0
              pat_len(3) = lam
            end if
          end if
        else
          if(cff < 0.0 .and. dscr_det > 0.0) then
            dis_det_bou = - cff - dsqrt(dscr_det)
            sec_sol = - cff + dsqrt(dscr_det)
            if(lam < sec_sol) then
              if(lam > dis_det_bou) then
                pat_len(1) = lam - dis_det_bou
                pat_len(2) = dis_det_bou
                pat_len(3) = lam
              else
                pat_len(1) = 0.0
                pat_len(2) = lam
                pat_len(3) = lam
              end if
            else
              if(lam < dis_cel_bou) then
                pat_len(1) = sec_sol - dis_det_bou
                pat_len(2) = lam - sec_sol + dis_det_bou
                pat_len(3) = lam
              else
                pat_len(1) = sec_sol - dis_det_bou
                pat_len(2) = dis_cel_bou - sec_sol + dis_det_bou
                pat_len(3) = dis_cel_bou
              end if
            end if
          else
            if(lam < dis_cel_bou) then
              pat_len(1) = 0.0
              pat_len(2) = lam
              pat_len(3) = lam
            else
              pat_len(1) = 0.0
              pat_len(2) = dis_cel_bou
              pat_len(3) = dis_cel_bou
            end if
          end if
        end if
        flux(:, grp) = flux(:, grp) + wgt * pat_len(:)
        if(lam > dis_cel_bou) exit
        !****************************Neutron Interactions***********************
        call simulate_collision()
        if(grp > n_grp) exit
        !***********************************************************************
        x0 = x0 + lam * wx0
        y0 = y0 + lam * wy0
        z0 = z0 + lam * wz0
        !t1 = dacos(cos_t1)
        sin_t1 = dsqrt(1.0d0 - cos_t1 * cos_t1)
        f1 = pi2 * rnd()
        cos_f1 = dcos(f1)
        sin_f1 = dsin(f1)
        wx1 = sin_t1 * cos_f1
        wy1 = sin_t1 * sin_f1
        wz1 = cos_t1
        !***********************************************************************
        wx0 = wx0 * wz1 + cos_f0 * wx1 * wz0 - sin_f0 * wy1
        wy0 = wy0 * wz1 + sin_f0 * wx1 * wz0 + cos_f0 * wy1
        wz0 = wz0 * wz1 - sin_t0 * wx1
        !cos_t0 = wz0
        sin_t0 = dsqrt(1.0d0 - wz0 * wz0)
        cos_f0 = wx0 / sin_t0
        sin_f0 = wy0 / sin_t0
      end do
    end do
    !flux = reshape(source = (/(flux(:, grp) / vol_cel(:), grp = 1, n_grp)/), shape = (/3, n_grp/))
    flux(1, :) = flux(1, :) / vol_cel(1)
    flux(2, :) = flux(2, :) / vol_cel(2)
    flux(3, :) = flux(3, :) / vol_cel(3)
    flx_cyc(:, :, cyc) = flux
  end do
  !*****************************************************************************
  flx_m = sum(flx_cyc, dim = 3) / size(flx_cyc, dim = 3) / n_his
  do grp = 1, n_grp
    st_dev(1, grp) = dsqrt(sum((flx_cyc(1, grp, :) / n_his - flx_m(1, grp))**2) / (size(flx_cyc, dim = 3) - 1.0d0))
    st_dev(2, grp) = dsqrt(sum((flx_cyc(2, grp, :) / n_his - flx_m(2, grp))**2) / (size(flx_cyc, dim = 3) - 1.0d0))
    st_dev(3, grp) = dsqrt(sum((flx_cyc(3, grp, :) / n_his - flx_m(3, grp))**2) / (size(flx_cyc, dim = 3) - 1.0d0))
  end do
  !*****************************************************************************
  open(66, file = 'output.txt')
  do grp = 1, n_grp
    write(66, '(3X, I3, 4X, 3(4X, 1pE13.6))') grp, flx_m(1:3, grp)
  end do
  write(66, *)
  do grp = 1, n_grp
    write(66, '(3X, I3, 4X, 3(4X, 1pE13.6))') grp, st_dev(1:3, grp)
  end do
  close(66)
end program sphere

subroutine simulate_collision()
  use NucDat
  use NeutrParam, only : cos_t1, grp, wgt
  implicit none
  ! Variables
  integer(4) :: grp0, i
  real(4) :: gamma, rnd
  real(8) :: sum
  ! Body of simulate_collision
  !****************************Interaction in Hydrogen**************************
  if(rnd() < p_h(grp)) then
    wgt = wgt * p_su_h(grp)
    gamma = rnd()
    sum = p_eng_h(grp, 1)
    eng_h = 1
    do while(gamma > sum .and. eng_h < 52)
      eng_h = eng_h + 1
      sum = sum + p_eng_h(grp, eng_h)
    end do
    grp0 = grp
    grp = grp + eng_h - 1
    if(grp > n_grp) return
    i = 1 + int(32.0 * rnd())
    cos_t1 = mu_h(grp0, eng_h, i) + rnd() * (mu_h(grp0, eng_h, i + 1) - mu_h(grp0, eng_h, i))
  else
    wgt = wgt * p_su(grp)
    if(rnd() < p_el(grp)) then
      !*************************Elastic Interaction*****************************
      gamma = rnd()
      sum = p_eng_el(grp, 1)
      eng_el = 1
      do while(gamma > sum .and. eng_el < 6)
        eng_el = eng_el + 1
        sum = sum + p_eng_el(grp, eng_el)
      end do
      grp0 = grp
      grp = grp + eng_el - 1
      if(grp > n_grp) return
      gamma = rnd()
      sum = p_mu_el(grp0, eng_el, 1)
      i = 1
      do while(gamma > sum .and. i < 5)
        i = i + 1
        sum = sum + p_mu_el(grp0, eng_el, i)
      end do
      cos_t1 = mu_el(grp0, eng_el, i)
    else
      !************************Inelastic Interaction****************************
      wgt = wgt * p_mul(grp)
      gamma = rnd()
      sum = p_mu_in(grp, 1)
      eng_in = 1
      do while(gamma > sum .and. eng_in < 52)
        eng_in = eng_in + 1
        sum = sum + p_mu_in(grp, eng_in)
      end do
      grp0 = grp
      grp = grp + eng_in - 1
      if(grp > n_grp) return
      if(rnd() > dabs(mu_in(grp0, eng_in))) then ! .or. mu_in(grp0, eng_in) == 0.0d0
        cos_t1 = 2.0d0 * rnd() - 1.0d0
      else
        if(mu_in(grp0, eng_in) > 0.0 ) cos_t1 = 1.0d0
        if(mu_in(grp0, eng_in) < 0.0 ) cos_t1 = -1.0d0
      end if
    end if
  end if
end subroutine simulate_collision

!*********************************Randomizer************************************
real(4) function rnd()
  do
    call random_number(rnd)
    if(rnd > 0.0) exit
  end do
end function
