!! Fortran 2003 + OpenACC GPU-resident thin client for non-intrusive CArl Time-PH (V2).
!! Zero coupling matrices C_i, zero band permutations, zero duplicated halo steppers in host codes.
module carl_ph_client_f
  use iso_c_binding
  implicit none
  private

  integer(c_int), parameter, public :: CARL_MODE_OFF     = 0
  integer(c_int), parameter, public :: CARL_MODE_FREE    = 1
  integer(c_int), parameter, public :: CARL_MODE_LINKED  = 2
  integer(c_int), parameter, public :: CARL_MODE_CORRECT = 3
  integer(c_int), parameter, public :: CARL_MODE_STOP    = 4

  integer(c_int), parameter, public :: CARL_ACT_NONE    = 0
  integer(c_int), parameter, public :: CARL_ACT_SAVE    = 1
  integer(c_int), parameter, public :: CARL_ACT_ZERO    = 2
  integer(c_int), parameter, public :: CARL_ACT_RESTORE = 3

  integer(c_int), parameter, public :: CARL_W_OWNER   = 0
  integer(c_int), parameter, public :: CARL_W_INVMULT = 1

  integer(c_int), bind(C, name="carl_probe_mode"), public :: carl_probe_mode

  public :: carl_init, carl_set_range, carl_register_band, carl_step, &
            carl_scatter_force, carl_gather_velocity, carl_linked, &
            carl_output_on, carl_finalize, carl_is_active, carl_get_nsub, carl_get_nb, &
            carl_set_dt_override, carl_get_dt_override

  type(c_ptr),        save :: cl = c_null_ptr
  integer(c_int64_t), save :: nb = 0
  integer(c_int32_t), save :: nsub = 1, isub = 1, fsign = 1
  real(c_double),     save :: g_dt_override = -1.0_c_double
  logical,            save :: staged = .true., g_node_first = .true., g_active = .false.
  integer(c_int32_t), allocatable, save         :: idx(:)
  real(c_double),     allocatable, save         :: w(:), alpha(:)
  real(c_double),     allocatable, target, save :: fb(:,:), fb_prev(:,:), vb(:,:)

  interface
    integer(c_int) function c_init(world, tr, model, hcomm, h) bind(C, name="carl_ph_init_f")
      import :: c_int, c_char, c_ptr
      integer(c_int), value :: world, model
      character(kind=c_char), intent(in) :: tr(*)
      integer(c_int), intent(out) :: hcomm
      type(c_ptr),    intent(out) :: h
    end function

    integer(c_int) function c_range(h, i0, i1) bind(C, name="carl_ph_set_range")
      import :: c_int, c_int64_t, c_ptr
      type(c_ptr), value :: h
      integer(c_int64_t), value :: i0, i1
    end function

    integer(c_int) function c_register(h, nn, sn, sc, xyz, imult, mass, smn, smc, &
                                       wts, fsgn, dt, nb_out, ns_out) &
        bind(C, name="carl_ph_register_band")
      import :: c_int, c_int32_t, c_int64_t, c_double, c_ptr
      type(c_ptr), value :: h, imult, mass
      integer(c_int64_t), value :: nn, sn, sc, smn, smc
      real(c_double), intent(in) :: xyz(*)
      integer(c_int), value :: wts, fsgn
      real(c_double), value :: dt
      integer(c_int64_t), intent(out) :: nb_out
      integer(c_int32_t), intent(out) :: ns_out
    end function

    integer(c_int) function c_map(h, pi, pw, pa, pfs) bind(C, name="carl_ph_band_map")
      import :: c_int, c_int32_t, c_ptr
      type(c_ptr), value :: h
      type(c_ptr), intent(out) :: pi, pw, pa
      integer(c_int32_t), intent(out) :: pfs
    end function

    integer(c_int) function c_bind(h, fh, vh, fd, vd, st) bind(C, name="carl_ph_bind_rows")
      import :: c_int, c_int32_t, c_ptr
      type(c_ptr), value :: h, fh, vh, fd, vd
      integer(c_int32_t), intent(out) :: st
    end function

    integer(c_int) function c_last_commits(h) bind(C, name="carl_ph_last_commits")
      import :: c_int, c_ptr
      type(c_ptr), value :: h
    end function

    integer(c_int) function c_step(h, it, is, act, pop) bind(C, name="carl_ph_step")
      import :: c_int, c_int32_t, c_int64_t, c_ptr
      type(c_ptr), value :: h
      integer(c_int64_t), intent(inout) :: it
      integer(c_int32_t), intent(out) :: is, act, pop
    end function

    integer(c_int) function c_fin(h) bind(C, name="carl_ph_finalize")
      import :: c_int, c_ptr
      type(c_ptr), intent(inout) :: h
    end function
  end interface

contains

  subroutine chk(ierr)
    integer(c_int), intent(in) :: ierr
    if (ierr /= 0) error stop "libcarl_ph_client: fatal error"
  end subroutine

  subroutine carl_init(world, model_id, host_comm, transport)
    integer, intent(in)  :: world, model_id
    integer, intent(out) :: host_comm
    character(*), intent(in), optional :: transport
    integer(c_int) :: hc
    character(:, kind=c_char), allocatable :: tr
    character(len=256) :: env_tr
    integer :: elen
    if (present(transport)) then
      tr = trim(transport)//c_null_char
      g_active = (len_trim(transport) > 0 .and. trim(transport) /= "none")
    else
      tr = c_null_char
      call get_environment_variable("CARL_PH_TRANSPORT", env_tr, length=elen)
      g_active = (elen > 0 .and. trim(env_tr) /= "none")
    end if
    call chk(c_init(int(world, c_int), tr, int(model_id, c_int), hc, cl))
    host_comm = hc
  end subroutine

  logical function carl_is_active()
    carl_is_active = g_active
  end function

  integer function carl_get_nsub()
    carl_get_nsub = nsub
  end function

  integer(c_int64_t) function carl_get_nb()
    carl_get_nb = nb
  end function

  subroutine carl_set_dt_override(dt_val)
    real(c_double), intent(in) :: dt_val
    g_dt_override = dt_val
  end subroutine

  real(c_double) function carl_get_dt_override()
    carl_get_dt_override = g_dt_override
  end function

  subroutine carl_set_range(i0, i1)
    integer, intent(in) :: i0, i1
    call chk(c_range(cl, int(i0, c_int64_t), int(i1, c_int64_t)))
  end subroutine

  ! xyz: (nn,3) if node_first=.true., or (3,nn) if node_first=.false. (also sets F/V layout!).
  ! inv_mult: (nn) 1/multiplicity.
  ! mass_scalar: optional (nn) isotropic lumped mass; mass_vec: optional (nn,3) or (3,nn) anisotropic mass.
  subroutine carl_register_band(xyz, node_first, inv_mult, weights, force_sign, dt, &
                                mass_scalar, mass_vec)
    real(c_double), contiguous, intent(in) :: xyz(:,:)
    logical, intent(in) :: node_first
    real(c_double), contiguous, target, intent(in) :: inv_mult(:)
    integer, intent(in) :: weights, force_sign
    real(c_double), intent(in) :: dt
    real(c_double), contiguous, target, intent(in), optional :: mass_scalar(:)
    real(c_double), contiguous, target, intent(in), optional :: mass_vec(:,:)

    integer(c_int64_t) :: nn, sn, sc, smn, smc, na
    integer(c_int32_t) :: st
    type(c_ptr) :: pm, pim, pi, pw, pa, fd, vd
    integer(c_int32_t), pointer :: ti(:)
    real(c_double),     pointer :: tw(:), ta(:)

    g_node_first = node_first
    nn = size(inv_mult, kind=c_int64_t)
    if (node_first) then
      sn = 1_c_int64_t
      sc = size(xyz, 1, kind=c_int64_t)
    else
      sn = 3_c_int64_t
      sc = 1_c_int64_t
    end if

    pim = c_null_ptr
    if (nn > 0) pim = c_loc(inv_mult(1))

    pm = c_null_ptr; smn = 1; smc = 0
    if (present(mass_scalar)) then
      if (nn > 0) pm = c_loc(mass_scalar(1))
      smn = 1_c_int64_t; smc = 0_c_int64_t
    else if (present(mass_vec)) then
      if (nn > 0) pm = c_loc(mass_vec(1,1))
      if (node_first) then
        smn = 1_c_int64_t; smc = size(mass_vec, 1, kind=c_int64_t)
      else
        smn = 3_c_int64_t; smc = 1_c_int64_t
      end if
    end if

    call chk(c_register(cl, nn, sn, sc, xyz, pim, pm, smn, smc, &
                        int(weights, c_int), int(force_sign, c_int), dt, nb, nsub))
    call chk(c_map(cl, pi, pw, pa, fsign))

    na = max(nb, 1_c_int64_t)
    allocate(idx(na), w(na), alpha(nsub), fb(3, na), fb_prev(3, na), vb(3, na))
    idx = 0; w = 0.0_c_double; fb = 0.0_c_double; fb_prev = 0.0_c_double; vb = 0.0_c_double
    if (nb > 0) then
      call c_f_pointer(pi, ti, [nb])
      call c_f_pointer(pw, tw, [nb])
      idx(1:nb) = ti(1:nb)
      w(1:nb)   = tw(1:nb)
    end if
    call c_f_pointer(pa, ta, [nsub])
    alpha(1:nsub) = ta(1:nsub)

    !$acc enter data copyin(idx, w, fb_prev) create(fb, vb)
    fd = c_null_ptr; vd = c_null_ptr
#if defined(_OPENACC) || defined(OPENACC)
    !$acc host_data use_device(fb, vb)
    fd = c_loc(fb(1,1))
    vd = c_loc(vb(1,1))
    !$acc end host_data
#endif
    call chk(c_bind(cl, c_loc(fb(1,1)), c_loc(vb(1,1)), fd, vd, st))
    staged = (st /= 0)
  end subroutine

  logical function carl_step(it, act)
    integer, intent(inout) :: it
    integer, intent(out)   :: act
    integer(c_int64_t) :: it8
    integer(c_int32_t) :: a4, pop
    integer(c_int64_t) :: k, c

    ! Snapshot fb -> fb_prev BEFORE c_step receives the next pass fb!
    if (nb > 0 .and. c_last_commits(cl) /= 0) then
      !$acc parallel loop collapse(2) present(fb, fb_prev)
      do k = 1, nb
        do c = 1, 3
          fb_prev(c, k) = fb(c, k)
        end do
      end do
      if (staged) fb_prev(:, 1:nb) = fb(:, 1:nb)
    end if

    it8 = int(it, c_int64_t)
    carl_step = (c_step(cl, it8, isub, a4, pop) /= 0)
    it  = int(it8)
    act = int(a4)

    if (.not. carl_step) return

    if (nb > 0 .and. pop == 2) then
      !$acc parallel loop collapse(2) present(fb_prev)
      do k = 1, nb
        do c = 1, 3
          fb_prev(c, k) = 0.0_c_double
        end do
      end do
      if (staged) fb_prev(:, 1:nb) = 0.0_c_double
    end if

    if (nb > 0 .and. isub == 1 .and. &
        (carl_probe_mode == CARL_MODE_LINKED .or. carl_probe_mode == CARL_MODE_CORRECT)) then
      !$acc update device(fb) if(staged)
    end if
  end function

  ! Inject band coupling force BEFORE native MPI assembly.
  ! F must be device-resident (if OpenACC) and contiguous.
  subroutine carl_scatter_force(F, async_q)
    real(c_double), contiguous, intent(inout) :: F(:,:)
    integer, intent(in), optional :: async_q
    integer(c_int64_t) :: ntot, sn, sc
    real(c_double) :: c_prev, c_cur, a, sgn

    if (nb == 0 .or. carl_probe_mode == CARL_MODE_OFF) return
    ntot = size(F, kind=c_int64_t)
    if (g_node_first) then
      sn = 1_c_int64_t
      sc = size(F, 1, kind=c_int64_t)
    else
      sn = 3_c_int64_t
      sc = 1_c_int64_t
    end if

    a   = alpha(isub)
    sgn = real(fsign, c_double)
    select case (carl_probe_mode)
    case (CARL_MODE_FREE)
      c_prev = sgn * (1.0_c_double - a)
      c_cur  = 0.0_c_double
    case (CARL_MODE_LINKED)
      c_prev = 0.0_c_double
      c_cur  = sgn * a
    case (CARL_MODE_CORRECT)
      c_prev = sgn * (1.0_c_double - a)
      c_cur  = sgn * a
    case default
      return
    end select
    if (c_prev == 0.0_c_double .and. c_cur == 0.0_c_double) return

    if (present(async_q)) then
      call k_scatter_async(ntot, F, nb, idx, w, fb_prev, fb, c_prev, c_cur, sn, sc, async_q)
    else
      call k_scatter(ntot, F, nb, idx, w, fb_prev, fb, c_prev, c_cur, sn, sc)
    end if
  end subroutine

  ! Gather band velocity after corrector on final substep isub == nsub.
  ! For staggered leapfrog solvers (SEM3D), pass A=accel and coef_a=-0.5*dt so v_colloc = V + coef_a * A.
  subroutine carl_gather_velocity(V, A, coef_a, async_q)
    real(c_double), contiguous, intent(in) :: V(:,:)
    real(c_double), contiguous, intent(in), optional :: A(:,:)
    real(c_double), intent(in), optional :: coef_a
    integer, intent(in), optional :: async_q
    integer(c_int64_t) :: ntot, sn, sc
    real(c_double) :: ca

    if (carl_probe_mode == CARL_MODE_OFF .or. isub /= nsub) return
    if (nb > 0) then
      ntot = size(V, kind=c_int64_t)
      if (g_node_first) then
        sn = 1_c_int64_t
        sc = size(V, 1, kind=c_int64_t)
      else
        sn = 3_c_int64_t
        sc = 1_c_int64_t
      end if
      ca = 0.0_c_double
      if (present(coef_a)) ca = coef_a
      if (present(A) .and. ca /= 0.0_c_double) then
        if (present(async_q)) then
          call k_gather_stagger_async(ntot, V, A, ca, nb, idx, w, vb, sn, sc, async_q)
          !$acc wait(async_q)
        else
          call k_gather_stagger(ntot, V, A, ca, nb, idx, w, vb, sn, sc)
        end if
      else
        if (present(async_q)) then
          call k_gather_async(ntot, V, nb, idx, w, vb, sn, sc, async_q)
          !$acc wait(async_q)
        else
          call k_gather(ntot, V, nb, idx, w, vb, sn, sc)
        end if
      end if
      !$acc update self(vb) if(staged)
    else if (present(async_q)) then
      !$acc wait(async_q)
    end if
  end subroutine

  subroutine k_scatter(n, F, nb_l, idx_l, w_l, fp_l, fn_l, cp, cn, sn, sc)
    integer(c_int64_t), intent(in) :: n, nb_l, sn, sc
    real(c_double), intent(inout) :: F(n)
    integer(c_int32_t), intent(in) :: idx_l(nb_l)
    real(c_double), intent(in) :: w_l(nb_l), fp_l(3, nb_l), fn_l(3, nb_l), cp, cn
    integer(c_int64_t) :: k, c, pos
    !$acc parallel loop collapse(2) present(F, idx_l, w_l, fp_l, fn_l) private(pos)
    do k = 1, nb_l
      do c = 0, 2
        pos = 1_c_int64_t + int(idx_l(k), c_int64_t)*sn + c*sc
        F(pos) = F(pos) + w_l(k) * (cp * fp_l(c+1, k) + cn * fn_l(c+1, k))
      end do
    end do
  end subroutine

  subroutine k_scatter_async(n, F, nb_l, idx_l, w_l, fp_l, fn_l, cp, cn, sn, sc, q)
    integer(c_int64_t), intent(in) :: n, nb_l, sn, sc
    integer, intent(in) :: q
    real(c_double), intent(inout) :: F(n)
    integer(c_int32_t), intent(in) :: idx_l(nb_l)
    real(c_double), intent(in) :: w_l(nb_l), fp_l(3, nb_l), fn_l(3, nb_l), cp, cn
    integer(c_int64_t) :: k, c, pos
    !$acc parallel loop collapse(2) async(q) present(F, idx_l, w_l, fp_l, fn_l) private(pos)
    do k = 1, nb_l
      do c = 0, 2
        pos = 1_c_int64_t + int(idx_l(k), c_int64_t)*sn + c*sc
        F(pos) = F(pos) + w_l(k) * (cp * fp_l(c+1, k) + cn * fn_l(c+1, k))
      end do
    end do
  end subroutine

  subroutine k_gather(n, V, nb_l, idx_l, w_l, vb_l, sn, sc)
    integer(c_int64_t), intent(in) :: n, nb_l, sn, sc
    real(c_double), intent(in) :: V(n)
    integer(c_int32_t), intent(in) :: idx_l(nb_l)
    real(c_double), intent(in) :: w_l(nb_l)
    real(c_double), intent(inout) :: vb_l(3, nb_l)
    integer(c_int64_t) :: k, c, pos
    !$acc parallel loop collapse(2) present(V, idx_l, w_l, vb_l) private(pos)
    do k = 1, nb_l
      do c = 0, 2
        pos = 1_c_int64_t + int(idx_l(k), c_int64_t)*sn + c*sc
        vb_l(c+1, k) = w_l(k) * V(pos)
      end do
    end do
  end subroutine

  subroutine k_gather_async(n, V, nb_l, idx_l, w_l, vb_l, sn, sc, q)
    integer(c_int64_t), intent(in) :: n, nb_l, sn, sc
    integer, intent(in) :: q
    real(c_double), intent(in) :: V(n)
    integer(c_int32_t), intent(in) :: idx_l(nb_l)
    real(c_double), intent(in) :: w_l(nb_l)
    real(c_double), intent(inout) :: vb_l(3, nb_l)
    integer(c_int64_t) :: k, c, pos
    !$acc parallel loop collapse(2) async(q) present(V, idx_l, w_l, vb_l) private(pos)
    do k = 1, nb_l
      do c = 0, 2
        pos = 1_c_int64_t + int(idx_l(k), c_int64_t)*sn + c*sc
        vb_l(c+1, k) = w_l(k) * V(pos)
      end do
    end do
  end subroutine

  subroutine k_gather_stagger(n, V, A, ca, nb_l, idx_l, w_l, vb_l, sn, sc)
    integer(c_int64_t), intent(in) :: n, nb_l, sn, sc
    real(c_double), intent(in) :: V(n), A(n), ca
    integer(c_int32_t), intent(in) :: idx_l(nb_l)
    real(c_double), intent(in) :: w_l(nb_l)
    real(c_double), intent(inout) :: vb_l(3, nb_l)
    integer(c_int64_t) :: k, c, pos
    !$acc parallel loop collapse(2) present(V, A, idx_l, w_l, vb_l) private(pos)
    do k = 1, nb_l
      do c = 0, 2
        pos = 1_c_int64_t + int(idx_l(k), c_int64_t)*sn + c*sc
        vb_l(c+1, k) = w_l(k) * (V(pos) + ca * A(pos))
      end do
    end do
  end subroutine

  subroutine k_gather_stagger_async(n, V, A, ca, nb_l, idx_l, w_l, vb_l, sn, sc, q)
    integer(c_int64_t), intent(in) :: n, nb_l, sn, sc
    integer, intent(in) :: q
    real(c_double), intent(in) :: V(n), A(n), ca
    integer(c_int32_t), intent(in) :: idx_l(nb_l)
    real(c_double), intent(in) :: w_l(nb_l)
    real(c_double), intent(inout) :: vb_l(3, nb_l)
    integer(c_int64_t) :: k, c, pos
    !$acc parallel loop collapse(2) async(q) present(V, A, idx_l, w_l, vb_l) private(pos)
    do k = 1, nb_l
      do c = 0, 2
        pos = 1_c_int64_t + int(idx_l(k), c_int64_t)*sn + c*sc
        vb_l(c+1, k) = w_l(k) * (V(pos) + ca * A(pos))
      end do
    end do
  end subroutine

  logical function carl_linked()
    carl_linked = (carl_probe_mode == CARL_MODE_LINKED)
  end function

  logical function carl_output_on()
    carl_output_on = (carl_probe_mode == CARL_MODE_OFF .or. carl_probe_mode == CARL_MODE_CORRECT)
  end function

  subroutine carl_finalize()
    if (allocated(fb)) then
      !$acc exit data delete(idx, w, fb_prev, fb, vb)
      deallocate(idx, w, alpha, fb, fb_prev, vb)
    end if
    call chk(c_fin(cl))
    g_active = .false.
  end subroutine

end module carl_ph_client_f
