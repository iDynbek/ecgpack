module gpu_backend
!CUDA backend for RG_2P matrix-element assembly. Compiled only with -DUSE_CUDA.
!
!The kernels call the host/device matrix-element routines in matelem.f90:
!MatrixElementsHSPerm_RG_2D when every Y+Y matrix is a plain particle permutation
!(Glob_YHYArePerms), MatrixElementsHS_RG_2D otherwise. Those routines read the
!managed mass and charge module arrays. The per-function matrices are built on the
!device from the nonlinear parameters by the same matelem.f90 routines the host uses;
!the Y+Y data is staged explicitly.
  use globvars        !Glob_* state, MPI symbols, wp / MPI_WP (via wp_def)
  use matelem,   only: MatrixElementsHS_RG_2D, MatrixElementsHSPerm_RG_2D, &
                       GradientEntryFromPacked_RG_2D, PackedIndex_RG_2D, &
                       PrecomputeFunction_L_A, PrecomputeFunction_AM_AMA
  use cudafor
  use cublas
  use cusolverDn
  implicit none
  private

  !Public surface used by the shared sources (every call site is #ifdef USE_CUDA):
  public :: gpu_backend_init      !collective one-time startup            (main)
  public :: gpu_finalize          !release device/handle at shutdown      (main)
  public :: gpu_eig_active
  public :: gpu_dsygvx
  public :: gpu_active            !.true. => use the CUDA ME backend      (matform)
  public :: gpu_build_HS          !energy matrix-element build            (matform)
  public :: gpu_build_HS_deriv    !energy+gradient matrix-element build   (matform)
  public :: gpu_terms_changed     !re-upload the Y+Y terms at next build  (workproc)
  public :: gpu_la_active         !.true. => method-I solve on the GPU    (workproc)
  public :: gpu_la_check          !.true. => shadow-check it on the host  (workproc)
  public :: gpu_la_invalidate     !force a full re-upload of the mirror   (main, workproc)
  public :: gpu_gsepiis           !GPU drop-in for linalg's GSEPIIS       (workproc)

  logical, save :: use_me    = .false.   !ECG_GPU=1
  !Solver switches: ECG_GPU=1 alone lets the program decide per solve (GPU_AUTO)
  integer, parameter :: GPU_OFF=0, GPU_AUTO=1, GPU_ON=2
  integer, parameter :: EIG_MIN_K = 200  !GPU_AUTO: smallest basis for the GPU method-G solve
  integer, save :: eig_mode = GPU_OFF    !method-G eigensolve (cuSOLVER); ECG_GPU_EIG=0/1 overrides
  integer, parameter :: LA_MIN_K = 700   !GPU_AUTO: smallest basis for the GPU method-I solve
  integer, save :: la_mode = GPU_OFF     !method-I eigensolve (GSEPIIS); ECG_GPU_LA=0/1 overrides
  logical, save :: la_check  = .false.   !ECG_GPU_LA_CHECK=1: verify the mirror and shadow the host solve
  integer, save :: batch_cap = 16384     !ECG_GPU_BATCH: max pairs per GPU call
  logical, save :: ctx_ready = .false.   !device context successfully initialised

  type(cusolverDnHandle), save :: eig_hdl
  logical, save :: eig_created = .false.
  integer, save :: eig_cap_n = 0, eig_cap_work = 0
  real(wp), device, allocatable, save :: dA(:,:), dB(:,:), dW(:), dwork(:)
  integer, device, allocatable, save :: dinfo(:)
  real(wp), allocatable, save :: hA(:,:), hB(:,:)

  !PERSISTENT MATRIX-ELEMENT WORKSPACE.
  !Everything below used to be allocated, filled and freed on EVERY call to the
  !chunk launchers. That is ruinous for the regime production actually runs in:
  !during an optimization sweep the changed functions are permuted to the end of
  !the basis, so one objective evaluation rebuilds only ~K pairs -- yet the old
  !code paid ~11 cudaMalloc + 11 cudaFree (cudaFree SYNCHRONIZES the device) and
  !re-uploaded the whole basis, all NumYHYTerms permutation matrices and the
  !physics constants for that small amount of work. Measured effect: 64 CPU ranks
  !beat one V100 by ~7x on small-K growth (see data/results/rg2p_h2h).
  !Now: allocated once, grown on demand, released in gpu_finalize. The constants
  !are uploaded once; the basis once per build instead of once per chunk.
  real(wp), device, allocatable, save :: d_Lm(:,:,:), d_Am(:,:,:)
  real(wp), device, allocatable, save :: d_AMm(:,:,:), d_AMAm(:,:,:), d_par(:,:)  !A*M, sym(A*M*A), parameters
  integer,  device, allocatable, save :: d_perm(:,:)       !Glob_YHYPerm (permutation form only)
  integer, device, allocatable, save :: d_im(:), d_imm(:)
  real(wp), device, allocatable, save :: d_YHY(:), d_coeff(:)
  integer,  device, allocatable, save :: d_k(:), d_l(:), d_gl(:)
  real(wp), device, allocatable, save :: d_H(:), d_S(:), d_Dk(:), d_Dl(:)
  integer, allocatable, save          :: im(:), imm(:)
  integer, save :: cap_basis = 0    !3rd extent of the staged basis arrays
  integer, save :: cap_pairs = 0    !length of the per-pair buffers
  integer, save :: cap_grad  = 0    !length of the gradient slabs
  integer, save :: cap_terms = 0    !NumYHYTerms the constants were staged for
  logical, save :: consts_ready = .false.

  !METHOD-I EIGENSOLVE ON THE GPU (gpu_gsepiis).
  !The device keeps a MIRROR of the host's Glob_H (lower triangle: H-lambda*S,
  !upper triangle: the unit factor U=L' of the LDL' factorization), Glob_S and
  !Glob_invD, with the host leading dimension. The mirror is kept equal to the
  !host arrays by one invariant, borrowed from the host algorithm itself:
  !GSEPIIS(k,n) trusts the factorization of the leading k-1 block, so nothing
  !with both indices < k can have changed since that block was factorized.
  !Each call therefore uploads only the entries with max(row,col) >= d, where
  !d = min(k, la_valid+1) and la_valid is how many leading indices the device
  !is known to hold. Anything that may break the invariant (a host solve, a new
  !BBOP step - the shift changes - or a reallocation) resets la_valid to 0.
  !ECG_GPU_LA_CHECK=1 verifies the untouched leading block bitwise on every call.
  !la_L holds the same factor transposed, L=U' in its strict lower triangle (its
  !upper triangle and diagonal are unused), so that both triangular solves of an
  !inverse iteration run as cuBLAS OP_N: U'y=b as Ly=b, then Ux=y. cuBLAS dtrsv
  !OP_T streams at about half the OP_N rate on a V100 (221 vs 442 GB/s, K=10000).
  !It is valid wherever la_M's upper triangle is (same la_valid).
  type(cublasHandle), save :: la_hdl
  logical, save :: la_created = .false.
  integer, save :: la_ld    = 0          !leading dimension the mirror was allocated for
  integer, save :: la_valid = 0          !leading indices known equal on host and device
  integer, save :: la_bufcap = 0
  real(wp), device, allocatable, save :: la_M(:,:), la_B(:,:), la_L(:,:)
  real(wp), device, allocatable, save :: la_invD(:), la_v(:), la_w(:), la_x(:), la_t(:), la_buf(:)
  integer,  device, allocatable, save :: la_err(:)
  real(wp), allocatable, save         :: la_hbuf(:)
  integer, parameter :: LA_RED = 256     !threads of the single-block reduction kernel (power of 2)
  !method-I kernels
  integer, parameter :: LA_NB   = 64     !rows per block (trsv, blocked LDLTF), tile size (symv)
  integer, parameter :: LA_SYCH = 16     !row tiles per symv work item
  integer, parameter :: LA_XCH  = 4      !tiles of x staged per shared-memory refill (trsv)
  integer, parameter :: LA_PB   = 1024   !threads of ii_post_kernel (power of 2)
  integer, save :: la_ntq    = 0         !ceil(la_ld/LA_NB)
  integer, save :: la_ivalid = 0         !rows whose diagonal-block inverses are current
  integer, save :: la_epoch  = 0         !trsv launch counter (block-done flags hold it)
  real(wp), device, allocatable, save :: la_sc(:), la_P(:,:), la_Q(:,:,:)
  real(wp), device, allocatable, save :: la_Inv(:,:,:), la_InvT(:,:,:), la_Wb(:,:), la_Gb(:,:)
  integer,  device, allocatable, save :: la_flags(:), la_cnt(:)

  integer, parameter :: NN  = Glob_AllowedNumOfPseudoParticles
  integer, parameter :: NNP = NN*(NN+1)/2   !max packed vech length; Dk/Dl are 2*np long (np=n(n+1)/2)
  integer, parameter :: CUF_BLK = 128       !threads/block. The term loop STRIDES (see the kernels), so
                                            !block size is independent of NumYHYTerms. The shared
                                            !MatrixElements costs ~254 regs/thread on device; 254*128 <
                                            !65536 (V100 per-block reg limit), so heavy atoms (large
                                            !NumYHYTerms, e.g. Carbon=720) launch instead of failing.
                                            !One-thread-per-term busted this at ~258 terms.
  !Cooperative gradient kernel (me_perm_grad_grp_kernel): GG_GPW groups of NN lanes per warp,
  !one Y+Y term per group at a time; per-group shared arrays carry a padded group index GG_GP.
  integer, parameter :: GG_BLK = 64                         !threads per block
  integer, parameter :: GG_GPW = 32/NN                      !groups per warp
  integer, parameter :: GG_NG  = (GG_BLK/32)*GG_GPW         !groups per block
  integer, parameter :: GG_GP  = GG_NG + 1 - mod(GG_NG,2)   !odd leading dimension (bank spread)
  integer, parameter :: GG_PT  = 2                          !sV slots after KV, KW: potential pairs
  integer, parameter :: GG_NV  = max(20, GG_PT+5*(NN/2))    !per-term vectors in shared memory
  integer, parameter :: GG_NR  = 11                         !per-lane partial sums

  !Signatures of matform's StoreHS / StoreHSD, matched exactly so those routines
  !can be handed in as callbacks. The chunk loops call them one pair at a time.
  abstract interface
    subroutine store_hs_cb(i,j,Hij,Sij)
      import :: wp
      integer,  intent(in) :: i,j
      real(wp), intent(in) :: Hij,Sij
    end subroutine store_hs_cb
    subroutine store_hsd_cb(i,j,Hij,Sij,Di,Dj)
      import :: wp, Glob_npt
      integer,  intent(in) :: i,j
      real(wp), intent(in) :: Hij,Sij
      real(wp), intent(in) :: Di(2*Glob_npt),Dj(2*Glob_npt)
    end subroutine store_hsd_cb
  end interface

contains

  ! ==========================================================================
  !  (0) FAIL-CLOSED STATUS CHECKING
  !  Every CUDA call returns a status that must be inspected: on the
  !  GPU a failure does not raise -- it silently leaves garbage in a buffer that
  !  then flows into the MPI reduction and corrupts EVERY rank. So on any error
  !  we print rich context (op, rank, node, device, error text) and MPI_ABORT --
  !  a single rank limping on with bad data poisons the whole run.
  ! ==========================================================================

  subroutine cuda_check(istat, ctx)
  !Abort the whole job if a CUDA runtime call failed (istat /= cudaSuccess).
    integer,      intent(in) :: istat
    character(*), intent(in) :: ctx
    integer :: dev, ierr, slen
    character(MPI_MAX_PROCESSOR_NAME) :: node
    if (istat == cudaSuccess) return
    node=''; slen=0; call MPI_Get_processor_name(node, slen, ierr)
    dev=-1;  ierr = cudaGetDevice(dev)
    write(*,'(1x,a)')            '================= GPU FATAL ================='
    write(*,'(1x,a,i0,a,a,a,i0)')'rank ',Glob_ProcID,'  node ',trim(node),'  device ',dev
    write(*,'(1x,a,a)')          'context: ',trim(ctx)
    write(*,'(1x,a,i0,a,a)')     'cuda status ',istat,': ',trim(cudaGetErrorString(istat))
    write(*,'(1x,a)')            '============================================='
    flush(6)
    call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
  end subroutine cuda_check

  subroutine solver_check(istat, info, ctx)
  !Abort on API failures. The device-side eigenproblem info is returned to
  !the G-method caller so it can apply its existing recovery policy.
    integer,      intent(in) :: istat, info
    character(*), intent(in) :: ctx
    integer :: dev, ierr, slen
    character(MPI_MAX_PROCESSOR_NAME) :: node
    if ((istat == CUSOLVER_STATUS_SUCCESS) .and. (info == 0)) return
    node=''; slen=0; call MPI_Get_processor_name(node, slen, ierr)
    dev=-1;  ierr = cudaGetDevice(dev)
    write(*,'(1x,a)')             '=============== cuSOLVER FATAL =============='
    write(*,'(1x,a,i0,a,a,a,i0)') 'rank ',Glob_ProcID,'  node ',trim(node),'  device ',dev
    write(*,'(1x,a,a)')           'context: ',trim(ctx)
    write(*,'(1x,a,i0,a,i0)')     'cusolver status ',istat,'   info ',info
    write(*,'(1x,a)')             '============================================'
    flush(6)
    call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
  end subroutine solver_check

  ! ==========================================================================
  !  (1) ORCHESTRATION -- env selection, lifecycle, chunked MPI builds
  ! ==========================================================================

  subroutine gpu_backend_init()
  !Read the env knobs on rank 0 and broadcast them so every rank agrees (the
  !on/off flag and the chunk size must match, or the per-chunk collective
  !ALLREDUCEs would deadlock/mismatch). Bring up the device context if enabled.
  !Called once, collectively, at startup.
    character(64) :: val
    character(24) :: txt
    integer       :: ios, tmp, local_rank, allok
    logical       :: ok
    if (Glob_ProcID==0) then
      call get_environment_variable('ECG_GPU', val, status=ios)
      use_me  = (ios==0) .and. (val(1:1)=='1')
      eig_mode = switch_mode('ECG_GPU_EIG', merge(GPU_AUTO, GPU_OFF, use_me))
      if (eig_mode == GPU_ON) use_me = .true.
      call get_environment_variable('ECG_GPU_BATCH', val, status=ios)
      if (ios==0) then
        read(val,*,iostat=ios) tmp
        if ((ios==0).and.(tmp>0)) batch_cap = tmp
      endif
      la_mode = switch_mode('ECG_GPU_LA', merge(GPU_AUTO, GPU_OFF, use_me))
      call get_environment_variable('ECG_GPU_LA_CHECK', val, status=ios)
      la_check = (ios==0).and.(val(1:1)=='1')
      if ((la_mode /= GPU_OFF).and.(Glob_NumOfProcs>1)) then
        !The host method-I routines take MPI-parallel branches at np>1; the GPU
        !solve is written for the single-rank case only.
        write(*,'(1x,a)') '  method-I solve stays on the CPU: the GPU solver needs exactly 1 MPI process'
        la_mode = GPU_OFF
      endif
      if (la_mode == GPU_OFF) la_check = .false.
      write(*,'(1x,a)')             '---------------- GPU backend ----------------'
      write(*,'(1x,a,l1,a,i0)')     '  ME on GPU=',use_me,'   batch=',batch_cap
      if (.not.use_me) write(*,'(1x,a)') '  (GPU disabled: matrix elements run on CPU)'
      txt = mode_text(eig_mode, EIG_MIN_K)
      write(*,'(1x,a,a)')           '  method-G solve on GPU=',trim(txt)
      txt = mode_text(la_mode, LA_MIN_K)
      write(*,'(1x,a,a,a,l1)')      '  method-I solve on GPU=',trim(txt),'   check=',la_check
      write(*,'(1x,a)')             '---------------------------------------------'
    endif
    call MPI_BCAST(eig_mode,   1, MPI_INTEGER, 0, MPI_COMM_WORLD, Glob_MPIErrCode)
    call MPI_BCAST(use_me,     1, MPI_LOGICAL, 0, MPI_COMM_WORLD, Glob_MPIErrCode)
    call MPI_BCAST(batch_cap,  1, MPI_INTEGER, 0, MPI_COMM_WORLD, Glob_MPIErrCode)
    call MPI_BCAST(la_mode,    1, MPI_INTEGER, 0, MPI_COMM_WORLD, Glob_MPIErrCode)
    call MPI_BCAST(la_check,   1, MPI_LOGICAL, 0, MPI_COMM_WORLD, Glob_MPIErrCode)
    if ((.not.use_me).and.(la_mode == GPU_OFF)) return

    !Bring up the device context on every rank, then agree COLLECTIVELY: if ANY
    !rank failed to acquire a GPU, abort everywhere. Never let some ranks run the
    !CUDA path while others silently fall back -- that diverges the per-chunk
    !ALLREDUCE and hangs the job.
    local_rank = node_local_rank()
    ok = gpu_init(local_rank)
    allok = 0; if (ok) allok = 1
    call MPI_ALLREDUCE(MPI_IN_PLACE, allok, 1, MPI_INTEGER, MPI_MIN, MPI_COMM_WORLD, Glob_MPIErrCode)
    if (allok /= 1) then
      if (Glob_ProcID==0) write(*,'(1x,a)') &
        'FATAL gpu_backend_init: GPU requested but >=1 rank has no usable device'
      flush(6); call MPI_ABORT(MPI_COMM_WORLD, 1, Glob_MPIErrCode)
    endif
    ctx_ready = .true.
  end subroutine gpu_backend_init

  integer function node_local_rank()
  !Rank index among the ranks that share this physical node -- the correct basis
  !for GPU selection (world rank % nGPUs is wrong across multiple nodes).
    integer :: comm, lrank, ierr
    call MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, 0, &
                             MPI_INFO_NULL, comm, ierr)
    call MPI_Comm_rank(comm, lrank, ierr)
    call MPI_Comm_free(comm, ierr)
    node_local_rank = lrank
  end function node_local_rank

  logical function gpu_active()
    gpu_active = use_me
  end function gpu_active

  integer function switch_mode(name, default_mode)
  !Mode of a solver switch: ECG_GPU_...=1 forces the GPU, any other value forces
  !the CPU, and an unset (or empty) variable gives default_mode.
    character(*), intent(in) :: name
    integer, intent(in)      :: default_mode
    character(64) :: val
    integer       :: ios
    call get_environment_variable(name, val, status=ios)
    if ((ios/=0).or.(len_trim(val)==0)) then
      switch_mode = default_mode
    else if (val(1:1)=='1') then
      switch_mode = GPU_ON
    else
      switch_mode = GPU_OFF
    endif
  end function switch_mode

  character(24) function mode_text(mode, kmin)
  !Banner text of a solver switch.
    integer, intent(in) :: mode, kmin
    select case (mode)
    case (GPU_ON)   ; mode_text = 'T'
    case (GPU_AUTO) ; write(mode_text,'(a,i0,a)') 'auto (K>=',kmin,')'
    case default    ; mode_text = 'F'
    end select
  end function mode_text

  logical function memory_fits(bytes, held)
  !.true. if a workspace of this many bytes fits on the device. held: bytes that
  !are freed before it is allocated. 512 MB stay free for the matrix elements.
    real(8), intent(in) :: bytes, held
    integer(kind=cuda_count_kind) :: free, total
    memory_fits = .false.
    if (cudaMemGetInfo(free, total) /= cudaSuccess) return
    memory_fits = (bytes + 512.0d0*1024.0d0**2 <= real(free,8) + held)
  end function memory_fits

  subroutine report_solver(letter, state, last, n)
  !Print which solver is used, only when that changes. Called on rank 0.
    character(1), intent(in) :: letter
    integer, intent(in)      :: state, n    !state: 1 GPU, 2 CPU (small basis), 3 CPU (memory)
    integer, intent(inout)   :: last
    if (state == last) return
    last = state
    select case (state)
    case (1) ; write(*,'(1x,a,a,a,i0,a)') 'Method-',letter,' solve: GPU (K=',n,')'
    case (2) ; write(*,'(1x,a,a,a,i0,a)') 'Method-',letter,' solve: CPU (K=',n,', too small to gain from the GPU)'
    case (3) ; write(*,'(1x,a,a,a,i0,a)') 'Method-',letter,' solve: CPU (K=',n,', not enough free GPU memory)'
    end select
  end subroutine report_solver

  logical function gpu_eig_active(n, spectrum)
  !.true. if this method-G solve of size n goes to the GPU. Called on rank 0 only.
  !spectrum (optional, .true.): the caller also prints the other eigenvalues, which
  !the GPU solver does not compute, so only an explicit ECG_GPU_EIG=1 uses it there.
    integer, intent(in) :: n
    logical, intent(in), optional :: spectrum
    logical, save :: fits = .false.
    integer, save :: n_checked = -1, last = 0
    integer :: state
    gpu_eig_active = (eig_mode /= GPU_OFF) .and. ctx_ready
    if (.not.gpu_eig_active) return
    if (present(spectrum)) then
      if (spectrum) then
        gpu_eig_active = (eig_mode == GPU_ON)   !no report: the caller is in mid-line
        return
      endif
    endif
    state = 1
    if (eig_mode == GPU_AUTO) then
      if (n < EIG_MIN_K) then
        state = 2
      else
        if (n /= n_checked) then
          !two matrices and the cuSOLVER workspace
          fits = memory_fits(48.0d0*real(n,8)**2, 16.0d0*real(eig_cap_n,8)**2)
          n_checked = n
        endif
        if (.not.fits) state = 3
      endif
      gpu_eig_active = (state == 1)
    endif
    call report_solver('G', state, last, n)
  end function gpu_eig_active

  logical function gpu_la_active(n, ld)
  !.true. if this method-I solve of size n (leading dimension ld) goes to the GPU.
  !May change from one solve to the next: the host arrays are complete after every
  !GPU solve, and SolveGSEPIIS invalidates the mirror after every host solve.
    integer, intent(in) :: n, ld
    logical, save :: fits = .false.
    integer, save :: ld_checked = -1, last = 0
    integer :: state
    gpu_la_active = (la_mode /= GPU_OFF) .and. ctx_ready
    if (.not.gpu_la_active) return
    state = 1
    if (la_mode == GPU_AUTO) then
      if (n < LA_MIN_K) then
        state = 2
      else
        if (ld /= ld_checked) then
          !three ld x ld matrices plus about 2% of kernel scratch (la_prepare)
          fits = memory_fits(24.5d0*real(ld,8)**2, 24.0d0*real(max(la_ld,0),8)**2)
          ld_checked = ld
        endif
        if (.not.fits) state = 3
      endif
      gpu_la_active = (state == 1)
    endif
    call report_solver('I', state, last, n)
  end function gpu_la_active

  logical function gpu_la_check()
    gpu_la_check = la_check
  end function gpu_la_check

  subroutine gpu_la_invalidate()
  !The next gpu_gsepiis call re-uploads the whole mirror (see the comment at
  !la_valid). Cheap: it only resets a counter.
    la_valid = 0
  end subroutine gpu_la_invalidate

  subroutine gpu_terms_changed()
  !Call after changing Glob_YHYMatr/Glob_YHYCoeff: the next build re-uploads them.
  !stage_constants cannot see a change that keeps the number of terms, and method
  !Q would then mix host rows (new coefficients) with device rows (old ones).
    consts_ready = .false.
  end subroutine gpu_terms_changed

  subroutine stage_constants()
  !Upload the per-run invariants: the Y+Y permutation matrices and their
  !coefficients. Mass and scaled charge use shared managed module arrays.
  !They do not change during a basis build, so they are staged once and again after
  !gpu_terms_changed (ExpectationValues rebuilds the symmetry block mid-run).
    integer :: n, nterms
    n = Glob_n; nterms = Glob_NumYHYTerms
    if (consts_ready .and. (cap_terms == nterms)) return
    if (allocated(d_YHY)) deallocate(d_YHY, d_coeff)
    allocate(d_YHY(n*n*nterms), d_coeff(nterms))
    call cuda_check(cudaMemcpy(d_YHY,   Glob_YHYMatr,  n*n*nterms), 'stage_constants: YHY matrices')
    call cuda_check(cudaMemcpy(d_coeff, Glob_YHYCoeff, nterms),     'stage_constants: YHY coefficients')
    if (allocated(d_perm)) deallocate(d_perm)
    if (Glob_YHYArePerms) then
      allocate(d_perm(n,nterms))
      call cuda_check(cudaMemcpy(d_perm, Glob_YHYPerm, n*nterms), 'stage_constants: YHY permutations')
    endif
    cap_terms = nterms; consts_ready = .true.
  end subroutine stage_constants

  subroutine stage_basis(n, np, Kmax)
  !Upload the np x Kmax nonlinear parameters ONCE per build and build L, A (and, for the
  !permutation form, A*M and sym(A*M*A)) on the device, one thread per function, with the
  !host's routines (PrecomputeFunction_L_A, PrecomputeFunction_AM_AMA). Shipping the
  !parameters instead of 2-4 n x n x K matrices built on the host was 1.6 -> 0.4 ms per
  !build at C K=8000 (H100). The buffers only ever grow.
    integer, intent(in) :: n, np, Kmax
    integer :: perm_form
    if (Kmax > cap_basis) then
      if (allocated(im))   deallocate(im, imm)
      if (allocated(d_Lm)) deallocate(d_Lm, d_Am, d_AMm, d_AMAm, d_par, d_im, d_imm)
      allocate(im(Kmax), imm(Kmax))
      allocate(d_Lm(n,n,Kmax), d_Am(n,n,Kmax), d_AMm(n,n,Kmax), d_AMAm(n,n,Kmax))
      allocate(d_par(np,Kmax), d_im(Kmax), d_imm(Kmax))
      cap_basis = Kmax
    endif
    im(1:Kmax) = Glob_Index(1:Kmax,1)
    imm(1:Kmax) = Glob_Index(1:Kmax,2)
    call cuda_check(cudaMemcpy(d_im, im, Kmax), 'stage_basis: angular index')
    call cuda_check(cudaMemcpy(d_imm, imm, Kmax), 'stage_basis: second angular index')
    call cuda_check(cudaMemcpy(d_par, Glob_NonlinParam(1:np,1:Kmax), np*Kmax), 'stage_basis: parameters')
    perm_form = 0
    if (Glob_YHYArePerms) perm_form = 1
    call stage_kernel<<<(Kmax+127)/128, 128>>>(d_par, np, Kmax, perm_form, d_Lm, d_Am, d_AMm, d_AMAm)
    call cuda_check(cudaGetLastError(), 'stage_basis: launch')
  end subroutine stage_basis

  attributes(global) subroutine stage_kernel(par, np, Kmax, perm_form, Lm, Am, AMm, AMAm)
  !One thread per basis function g: L, A (and A*M, sym(A*M*A) if perm_form /= 0).
    integer, value :: np, Kmax, perm_form
    real(wp) :: par(np,Kmax), Lm(NN,NN,Kmax), Am(NN,NN,Kmax), AMm(NN,NN,Kmax), AMAm(NN,NN,Kmax)
    integer  :: g
    g = (blockIdx%x-1)*blockDim%x + threadIdx%x
    if (g > Kmax) return
    call PrecomputeFunction_L_A(par(1,g), Lm(1,1,g), Am(1,1,g))
    if (perm_form /= 0) call PrecomputeFunction_AM_AMA(Am(1,1,g), AMm(1,1,g), AMAm(1,1,g))
  end subroutine stage_kernel

  subroutine ensure_pair_capacity(npairs, npt2, need_grad)
  !Grow the per-pair buffers if this build needs more room than the last one.
    integer, intent(in) :: npairs, npt2
    logical, intent(in) :: need_grad
    if (npairs > cap_pairs) then
      if (allocated(d_k)) deallocate(d_k, d_l, d_gl, d_H, d_S)
      allocate(d_k(npairs), d_l(npairs), d_gl(npairs), d_H(npairs), d_S(npairs))
      cap_pairs = npairs
    endif
    if (need_grad) then
      if (npairs*npt2 > cap_grad) then
        if (allocated(d_Dk)) deallocate(d_Dk, d_Dl)
        allocate(d_Dk(npairs*npt2), d_Dl(npairs*npt2))
        cap_grad = npairs*npt2
      endif
    endif
  end subroutine ensure_pair_capacity

  subroutine gpu_build_HS(Nmin,Nmax,store)
  !Energy-only matrix-element build over the basis pair triangle [Nmin,Nmax],
  !processed in fixed-size chunks so neither host nor device memory scales with
  !the whole K(K+1)/2 pair list. Each pair's summed H/S is handed back via the
  !store callback (matform's StoreHS). Every rank uses the same batch_cap, so the
  !per-chunk ALLREDUCE stays collective.
    integer, intent(in)    :: Nmin,Nmax
    procedure(store_hs_cb) :: store
    integer               :: n,np,k,l,npairs,ipair,nf,ip,batch
    integer, allocatable  :: k_list(:),l_list(:)
    real(wp),allocatable  :: Hout(:),Sout(:),Hout_r(:),Sout_r(:)
    n=Glob_n; np=Glob_np
    npairs = Nmax*(Nmax+1)/2 - (Nmin-1)*Nmin/2
    batch  = min(npairs, batch_cap)
    if ((Glob_ProcID==0).and.(npairs>batch)) &
      write(*,'(1x,a,i0,a,i0,a,i0,a)') 'GPU ME (energy): ',npairs, &
        ' pairs in ',(npairs+batch-1)/batch,' chunks of ',batch,' max'
    call stage_constants()                      !once per run
    call stage_basis(n, np, Nmax)               !once per build, not per chunk
    call ensure_pair_capacity(batch, 0, .false.)
    allocate(k_list(batch),l_list(batch),Hout(batch),Sout(batch),Hout_r(batch),Sout_r(batch))
    ipair=0; nf=0
    do k=Nmin,Nmax
      do l=k,1,-1
        ipair=ipair+1; nf=nf+1
        k_list(nf)=k; l_list(nf)=l
        if ((nf==batch).or.(ipair==npairs)) then
          call cuf_compute_matelem_batch(Nmax, k_list, l_list, nf, &
              Glob_NumYHYTerms, n, np, Glob_NumOfProcs, Glob_ProcID, &
              Hout, Sout)
          call MPI_ALLREDUCE(Hout,Hout_r,nf,MPI_WP,MPI_SUM,MPI_COMM_WORLD,Glob_MPIErrCode)
          call MPI_ALLREDUCE(Sout,Sout_r,nf,MPI_WP,MPI_SUM,MPI_COMM_WORLD,Glob_MPIErrCode)
          do ip=1,nf
            call store(k_list(ip),l_list(ip),Hout_r(ip),Sout_r(ip))
          enddo
          nf=0
        endif
      enddo
    enddo
    deallocate(k_list,l_list,Hout,Sout,Hout_r,Sout_r)
  end subroutine gpu_build_HS

  subroutine gpu_build_HS_deriv(Nmin,Nmax,store)
  !Energy+gradient build. The (2*np x pairs) gradient buffers are the memory
  !wall at large K, so the same chunking applies. Each pair's H/S and gradient
  !slabs are handed back via the store callback (matform's StoreHSD).
    integer, intent(in)     :: Nmin,Nmax
    procedure(store_hsd_cb) :: store
    integer               :: n,np,npt2,k,l,npairs,ipair,nf,ip,batch
    integer, allocatable  :: k_list(:),l_list(:),grad_l(:)
    real(wp),allocatable  :: Hout(:),Sout(:),Hout_r(:),Sout_r(:)
    real(wp),allocatable  :: Dkout(:,:),Dlout(:,:),Dkout_r(:,:),Dlout_r(:,:)
    n=Glob_n; np=Glob_np; npt2=np*2
    npairs = Nmax*(Nmax+1)/2 - (Nmin-1)*Nmin/2
    batch  = min(npairs, batch_cap)
    if ((Glob_ProcID==0).and.(npairs>batch)) &
      write(*,'(1x,a,i0,a,i0,a,i0,a)') 'GPU ME (grad): ',npairs, &
        ' pairs in ',(npairs+batch-1)/batch,' chunks of ',batch,' max'
    call stage_constants()                      !once per run
    call stage_basis(n, np, Nmax)               !once per build, not per chunk
    call ensure_pair_capacity(batch, npt2, .true.)
    allocate(k_list(batch),l_list(batch),grad_l(batch))
    allocate(Hout(batch),Sout(batch),Hout_r(batch),Sout_r(batch))
    allocate(Dkout(npt2,batch),Dlout(npt2,batch),Dkout_r(npt2,batch),Dlout_r(npt2,batch))
    ipair=0; nf=0
    do k=Nmin,Nmax
      do l=k,1,-1
        ipair=ipair+1; nf=nf+1
        k_list(nf)=k; l_list(nf)=l
        if ((l>Glob_nfru).and.(l/=k)) then
          grad_l(nf)=1
        else
          grad_l(nf)=0
        endif
        if ((nf==batch).or.(ipair==npairs)) then
          Dkout(1:npt2,1:nf)=ZERO
          Dlout(1:npt2,1:nf)=ZERO
          call cuf_compute_matelem_deriv_batch(Nmax, k_list, l_list, grad_l, nf, &
              Glob_NumYHYTerms, n, np, Glob_NumOfProcs, Glob_ProcID, &
              Hout, Sout, Dkout, Dlout)
          call MPI_ALLREDUCE(Hout, Hout_r, nf,      MPI_WP,MPI_SUM,MPI_COMM_WORLD,Glob_MPIErrCode)
          call MPI_ALLREDUCE(Sout, Sout_r, nf,      MPI_WP,MPI_SUM,MPI_COMM_WORLD,Glob_MPIErrCode)
          call MPI_ALLREDUCE(Dkout,Dkout_r,nf*npt2, MPI_WP,MPI_SUM,MPI_COMM_WORLD,Glob_MPIErrCode)
          if (Glob_nfo>1) &
          call MPI_ALLREDUCE(Dlout,Dlout_r,nf*npt2, MPI_WP,MPI_SUM,MPI_COMM_WORLD,Glob_MPIErrCode)
          do ip=1,nf
            call store(k_list(ip),l_list(ip),Hout_r(ip),Sout_r(ip), &
                       Dkout_r(1:npt2,ip),Dlout_r(1:npt2,ip))
          enddo
          nf=0
        endif
      enddo
    enddo
    deallocate(k_list,l_list,grad_l)
    deallocate(Hout,Sout,Hout_r,Sout_r)
    deallocate(Dkout,Dlout,Dkout_r,Dlout_r)
  end subroutine gpu_build_HS_deriv

  ! ==========================================================================
  !  (2) DEVICE CODE -- kernels and host launchers
  ! ==========================================================================

  !Energy kernel: one block per (k,l) pair; threads STRIDE over the permutation
  !terms. Each thread calls the shared MatrixElements (grad=false) for its terms.
  attributes(global) subroutine me_energy_kernel(Lm, Am, im, imm, np, Kmax, &
      k_list, l_list, YHYMatr, YHYCoeff, nterms, n, nprocs, procid, &
      Hout, Sout)
    integer, value   :: np, Kmax, nterms, n, nprocs, procid
    real(wp)         :: Lm(n,n,Kmax), Am(n,n,Kmax)
    integer          :: im(*), imm(*), k_list(*), l_list(*)
    real(wp)         :: YHYMatr(*), YHYCoeff(*)
    real(wp)         :: Hout(*), Sout(*)
    real(wp), shared :: sh_H, sh_S
    integer  :: pair_idx, j, qbase, k0, l0, istat
    real(wp) :: Hkl, Skl, Tkl, Vkl, coeff
    real(wp) :: dDk(2*NNP), dDl(2*NNP)   !unused energy-path gradient outputs
    real(wp) :: accH, accS               !this thread's partial sums

    pair_idx = blockIdx%x
    qbase = (pair_idx-1)*nterms - 1          !matches Fortran q=(i-1)*nterms-1
    k0    = k_list(pair_idx)                 !pair-only: hoist out of the term loop
    l0    = l_list(pair_idx)

    !Shared-memory atomicAdd reduction: the order of the additions varies from run to run.
    if (threadIdx%x==1) then
      sh_H=0.0_wp; sh_S=0.0_wp
    endif
    call syncthreads()
    !Each thread sums its own terms and does ONE shared atomic per value at the end:
    !per-term atomics had all 32 lanes of a warp collide on one address.
    accH = 0.0_wp; accS = 0.0_wp
    do j = threadIdx%x, nterms, blockDim%x   !STRIDED: block size independent of nterms
      if (mod(qbase+j, nprocs) == procid) then
        call MatrixElementsHS_RG_2D(im(k0), imm(k0), im(l0), imm(l0), Lm(1,1,k0), Lm(1,1,l0), &
                            Am(1,1,k0), Am(1,1,l0), &
                            YHYMatr((j-1)*n*n+1), &
                            Hkl, Skl, Tkl, Vkl, dDk, dDl, .false., .false.)
        coeff = YHYCoeff(j)
        accH = accH + coeff*Hkl
        accS = accS + coeff*Skl
      endif
    enddo
    istat = atomicadd(sh_H, accH)
    istat = atomicadd(sh_S, accS)
    call syncthreads()
    if (threadIdx%x==1) then
      Hout(pair_idx)=sh_H; Sout(pair_idx)=sh_S
    endif
  end subroutine me_energy_kernel

  !Host launcher for the energy build. The basis and the constants are already
  !resident (stage_basis / stage_constants), so this only ships the chunk's pair
  !list, launches, and collects H/S. No device allocation happens here.
  subroutine cuf_compute_matelem_batch(Kmax, k_list, l_list, npairs, &
      nterms, n, np, nprocs, procid, Hout, Sout)
    integer,  intent(in) :: Kmax, npairs, nterms, n, np, nprocs, procid
    integer,  intent(in) :: k_list(npairs), l_list(npairs)
    real(wp), intent(out):: Hout(npairs), Sout(npairs)
    integer  :: blk

    call cuda_check(cudaMemcpy(d_k, k_list, npairs), 'cuf_compute_matelem_batch: H2D k list')
    call cuda_check(cudaMemcpy(d_l, l_list, npairs), 'cuf_compute_matelem_batch: H2D l list')

    blk = min(nterms, CUF_BLK)
    if (Glob_YHYArePerms) then
      call me_perm_energy_kernel<<<npairs, blk>>>(d_Am, d_AMm, d_AMAm, d_im, d_imm, Kmax, d_k, d_l, &
          d_perm, d_coeff, nterms, n, nprocs, procid, d_H, d_S)
    else
      call me_energy_kernel<<<npairs, blk>>>(d_Lm, d_Am, d_im, d_imm, np, Kmax, d_k, d_l, &
          d_YHY, d_coeff, nterms, n, nprocs, procid, &
          d_H, d_S)
    endif
    call cuda_check(cudaGetLastError(),      'cuf_compute_matelem_batch: energy kernel launch')
    call cuda_check(cudaDeviceSynchronize(), 'cuf_compute_matelem_batch: energy kernel execution')

    call cuda_check(cudaMemcpy(Hout, d_H, npairs), 'cuf_compute_matelem_batch: D2H H')
    call cuda_check(cudaMemcpy(Sout, d_S, npairs), 'cuf_compute_matelem_batch: D2H S')
  end subroutine cuf_compute_matelem_batch

  !Energy+gradient kernel: one block per (k,l) pair; threads STRIDE over the terms.
  !Each thread calls the shared MatrixElements (grad_k=true, grad_l=flag) and
  !atomic-accumulates H,S and the gradient slabs Dk,Dl into shared memory.
  attributes(global) subroutine me_grad_kernel(Lm, Am, im, imm, np, Kmax, &
      k_list, l_list, grad_l_flag, YHYMatr, YHYCoeff, nterms, n, nprocs, procid, &
      Hout, Sout, Dkout, Dlout)
    integer, value   :: np, Kmax, nterms, n, nprocs, procid
    real(wp)         :: Lm(n,n,Kmax), Am(n,n,Kmax)
    integer          :: im(*), imm(*), k_list(*), l_list(*), grad_l_flag(*)
    real(wp)         :: YHYMatr(*), YHYCoeff(*)
    real(wp)         :: Hout(*), Sout(*), Dkout(*), Dlout(*)   !Dk/Dl slabs (2*np,npairs) flattened
    real(wp), shared :: sh_H, sh_S
    real(wp), shared :: sh_Dk(2*NNP), sh_Dl(2*NNP)
    integer  :: pair_idx, j, qbase, k0, l0, istat, q, npt2, nthr
    real(wp) :: Hkl, Skl, Tkl, Vkl, coeff, Dk(2*NNP), Dl(2*NNP)
    real(wp) :: accH, accS, accDk(2*NNP), accDl(2*NNP)   !this thread's partial sums
    logical  :: gl

    pair_idx = blockIdx%x
    nthr     = blockDim%x
    npt2     = 2*np
    if (threadIdx%x==1) then
      sh_H=0.0_wp; sh_S=0.0_wp
    endif
    do q=threadIdx%x,npt2,nthr    !stride-init the shared gradient slabs
      sh_Dk(q)=0.0_wp; sh_Dl(q)=0.0_wp
    enddo
    call syncthreads()

    qbase = (pair_idx-1)*nterms - 1
    k0    = k_list(pair_idx)                !pair-only: hoist out of the term loop
    l0    = l_list(pair_idx)
    gl    = (grad_l_flag(pair_idx)==1)
    !Each thread sums its own terms and does the shared atomics ONCE after its loop
    !(2+2*npt2 per thread per pair instead of per term): per-term atomics had all
    !32 lanes of a warp collide on one address.
    accH = 0.0_wp; accS = 0.0_wp
    do q=1,npt2
      accDk(q) = 0.0_wp; accDl(q) = 0.0_wp
    enddo
    do j = threadIdx%x, nterms, nthr        !STRIDED: block size independent of nterms
      if (mod(qbase+j, nprocs) == procid) then
        call MatrixElementsHS_RG_2D(im(k0), imm(k0), im(l0), imm(l0), Lm(1,1,k0), Lm(1,1,l0), &
                            Am(1,1,k0), Am(1,1,l0), &
                            YHYMatr((j-1)*n*n+1), &
                            Hkl, Skl, Tkl, Vkl, Dk, Dl, .true., gl)
        coeff = YHYCoeff(j)
        accH = accH + coeff*Hkl
        accS = accS + coeff*Skl
        do q=1,npt2
          accDk(q) = accDk(q) + coeff*Dk(q)
        enddo
        if (gl) then
          do q=1,npt2
            accDl(q) = accDl(q) + coeff*Dl(q)
          enddo
        endif
      endif
    enddo
    istat = atomicadd(sh_H, accH)
    istat = atomicadd(sh_S, accS)
    do q=1,npt2
      istat = atomicadd(sh_Dk(q), accDk(q))
      if (gl) istat = atomicadd(sh_Dl(q), accDl(q))
    enddo
    call syncthreads()

    if (threadIdx%x==1) then
      Hout(pair_idx)=sh_H; Sout(pair_idx)=sh_S
    endif
    do q=threadIdx%x,npt2,nthr    !stride-write the slabs back to global
      Dkout((pair_idx-1)*npt2+q)=sh_Dk(q)
      Dlout((pair_idx-1)*npt2+q)=sh_Dl(q)
    enddo
  end subroutine me_grad_kernel

  !Permutation-form kernels (Glob_YHYArePerms): same layout as the two kernels above, with
  !MatrixElementsHSPerm_RG_2D per term. Each thread sums its terms (and, for gradients, the
  !packed matrices Xk, Xl) before one shared atomic per value; after the block reduction the
  !gradient is formed once per pair (GradientEntryFromPacked_RG_2D), one entry per thread.
  attributes(global) subroutine me_perm_energy_kernel(Am, AMm, AMAm, im, imm, Kmax, k_list, l_list, &
      perm, YHYCoeff, nterms, n, nprocs, procid, Hout, Sout)
    integer, value   :: Kmax, nterms, n, nprocs, procid
    real(wp)         :: Am(n,n,Kmax), AMm(n,n,Kmax), AMAm(n,n,Kmax)
    integer          :: im(*), imm(*), k_list(*), l_list(*), perm(n,*)
    real(wp)         :: YHYCoeff(*), Hout(*), Sout(*)
    real(wp), shared :: sh_H, sh_S
    integer  :: pair_idx, j, qbase, k0, l0, istat
    real(wp) :: accH, accS
    real(wp) :: dX(2*NNP)                     !unused energy-path gradient accumulator

    pair_idx = blockIdx%x
    qbase = (pair_idx-1)*nterms - 1
    k0    = k_list(pair_idx)
    l0    = l_list(pair_idx)
    if (threadIdx%x==1) then
      sh_H=0.0_wp; sh_S=0.0_wp
    endif
    call syncthreads()
    accH = 0.0_wp; accS = 0.0_wp
    do j = threadIdx%x, nterms, blockDim%x
      if (mod(qbase+j, nprocs) == procid) then
        call MatrixElementsHSPerm_RG_2D(im(k0), imm(k0), im(l0), imm(l0), Am(1,1,k0), Am(1,1,l0), &
            AMm(1,1,k0), AMm(1,1,l0), AMAm(1,1,k0), AMAm(1,1,l0), perm(1,j), YHYCoeff(j), &
            .false., .false., accH, accS, dX, dX)
      endif
    enddo
    istat = atomicadd(sh_H, accH)
    istat = atomicadd(sh_S, accS)
    call syncthreads()
    if (threadIdx%x==1) then
      Hout(pair_idx)=sh_H; Sout(pair_idx)=sh_S
    endif
  end subroutine me_perm_energy_kernel

  !Cooperative permutation-form gradient kernel (used when Glob_YHYArePerms).
  !WHY: one thread per term needs ~5.5 KB of per-term state at nn=8 (R, Cm, W, ~20 vectors and
  !the 2*2*np gradient accumulators). That cannot live in 255 registers, so it sat in local
  !memory; at 256 threads/SM the working set (~1.4 MB) is far beyond L1 and every local access
  !went to L2. Here a GROUP of nn lanes evaluates one term: lane i owns row i of every n x n
  !matrix, the per-term matrices and vectors the lanes exchange live in shared memory (no
  !dynamically indexed private arrays), and a lane keeps only its own rows in registers.
  !Algebra is that of MatrixElementsHSPerm_RG_2D (the RG_2P kernel with the signs of the D-wave
  !prefactor: every tau333/tau334 term flips, see MatrixElementsHSPerm_RG_2D), except that R = inv(tAkl)
  !comes from a Gauss-Jordan elimination (the host: Cholesky, triangular inverse, product).
  !Also rounded differently: the sums over the lanes of a group (tau1.., Vkl, the sigma weights,
  !Cmat and dv accumulation order), the potential-energy divisions (1/m and 1/e1 products), and
  !the off-diagonal Z entries (formed from whichever row the lane owns).
  !Layout: block = GG_BLK threads = GG_NW warps; each warp holds GG_GPW groups of nn lanes (the
  !remaining 32 mod nn lanes idle in the term loop). Groups take the pair's terms (those of this
  !MPI rank) round-robin; every group of a block runs the same number of iterations (a missing
  !term is replaced by a real one with weight 0), so the warp never diverges at a syncwarp.
  !Gradient sums: Xk entry (i,i+d mod nn), d=0..nn/2, is a register of lane i (same slot for
  !every term); Xl is accumulated in the ket frame, whose packed index depends on the term, in a
  !per-group shared slab (the nn lanes of a group always hit distinct entries). Both are reduced
  !over the block once, after the last term; the gradient is then formed by GradientEntryFromPacked_RG_2D.
  attributes(global) subroutine me_perm_grad_grp_kernel(Lm, Am, AMm, AMAm, im, imm, Kmax, &
      k_list, l_list, grad_l_flag, perm, YHYCoeff, nterms, nprocs, procid, &
      Hout, Sout, Dkout, Dlout)
    integer, value   :: Kmax, nterms, nprocs, procid
    real(wp)         :: Lm(NN,NN,Kmax), Am(NN,NN,Kmax), AMm(NN,NN,Kmax), AMAm(NN,NN,Kmax)
    integer          :: im(*), imm(*), k_list(*), l_list(*), grad_l_flag(*), perm(NN,*)
    real(wp)         :: YHYCoeff(*)
    real(wp)         :: Hout(*), Sout(*), Dkout(*), Dlout(*)   !Dk/Dl slabs (2*np,npairs) flattened
    !per pair (block): the two functions' matrices and the scaled charges
    real(wp), shared :: sAk(NN,NN), sAl(NN,NN), sAMk(NN,NN), sAMl(NN,NN), sAMAk(NN,NN), sAMAl(NN,NN)
    real(wp), shared :: sCh(0:NN,0:NN)
    !per group (first index; GG_GP is odd so the groups of a warp fall in different banks)
    real(wp), shared :: sR(GG_GP,NN,NN)       !R = inv(tAkl)
    real(wp), shared :: sW(GG_GP,NN,NN)       !Cmat rows, then W' = ((12X+Cmat)*R)'
    real(wp), shared :: sPv(GG_GP,NN,2)       !Gauss-Jordan pivot row (double-buffered)
    real(wp), shared :: sV(GG_GP,NN,GG_NV)    !per-term vectors, one entry per lane
    real(wp), shared :: sRd(GG_GP,NN,GG_NR)   !per-lane partial sums
    real(wp), shared :: sXl(GG_GP,2*NNP)      !Xl of the group (ket frame)
    integer,  shared :: sPm(GG_GP,NN)         !the group's current permutation
    !per block: reduced sums
    real(wp), shared :: sXk(2*NNP), sXb(2*NNP), sH, sS
    integer, parameter :: ND = NN/2
    !sV slots
    integer, parameter :: KV=1, KW=2, DV1=3, DV2=4, DV3=5, DV4=6, PUV=7, PUB=8, PVK=9, PWK=10, &
                          U3=11, U33=12, Q1=13, Q2=14, Q3=15, Q4=16, U1=17, U11=18, U2=19, U22=20
    integer  :: tid, pair_idx, k0, l0, mk, mmk, ml, mml, qbase, j0, nown, nit, it, o, jt
    integer  :: lw, wid, gw, li, ig, gmask, q, ir, ic, i, j, k, kb, c, d, cc, cj, side, s1, s2, pli, pc, p, istat
    logical  :: gl, active
    integer  :: pm(NN)
    real(wp) :: wt, t, t1, t2, t3, t4, det, m, Skl, Hkl, Tkl, Vkl, h, tq
    real(wp) :: tau1, tau2, tau22, tau223, tau224, tau3, tau33, tau333, tau334
    real(wp) :: ui, bi, vi, wi, uj, bj, vj, wj, rii, e1, se1, alv, alb, gav, gab
    real(wp) :: ta, tb, tc, td, et, tn, c1w, t5m, t3m, ch, w1c, w2c, w5c, w6c, f4m, f4hm
    real(wp) :: sigK, sig1, sig2, sig5, sig6, vp, dv1v, dv2v, dv3v, dv4v, cdg
    real(wp) :: rm, r1, rs, sg, pp1, pp2, pp3, pp4
    real(wp) :: puvi, pubi, pvki, pwki, u1i, u11i, u2i, u22i, kll, gg, tf, zz
    real(wp) :: rw(NN), kr(NN), cmr(NN), br(NN), pv, rp, sc, fr
    real(wp) :: accHt, accSt, accH(0:ND), accS(0:ND)

    tid      = threadIdx%x
    pair_idx = blockIdx%x
    k0 = k_list(pair_idx); l0 = l_list(pair_idx)
    mk = im(k0); mmk = imm(k0); ml = im(l0); mml = imm(l0)
    gl = (grad_l_flag(pair_idx)==1)

    do q = tid, NN*NN, blockDim%x
      ic = (q-1)/NN + 1; ir = q - (ic-1)*NN
      sAk(ir,ic)  = Am(ir,ic,k0);  sAl(ir,ic)  = Am(ir,ic,l0)
      sAMk(ir,ic) = AMm(ir,ic,k0); sAMl(ir,ic) = AMm(ir,ic,l0)
      sAMAk(ir,ic) = AMAm(ir,ic,k0); sAMAl(ir,ic) = AMAm(ir,ic,l0)
    enddo
    do q = tid, (NN+1)*(NN+1), blockDim%x
      ic = (q-1)/(NN+1); ir = q-1 - ic*(NN+1)
      sCh(ir,ic) = Glob_ScaledPseudoChargeMatrix(ir,ic)
    enddo
    do q = tid, 2*NNP, blockDim%x
      sXk(q) = 0.0_wp; sXb(q) = 0.0_wp
      do i = 1, GG_GP
        sXl(i,q) = 0.0_wp
      enddo
    enddo
    if (tid==1) then
      sH = 0.0_wp; sS = 0.0_wp
    endif
    call syncthreads()

    lw  = iand(tid-1, 31)
    wid = (tid-1)/32
    gw  = lw/NN
    li  = lw - gw*NN + 1
    active = (gw < GG_GPW)
    ig  = wid*GG_GPW + gw + 1
    gmask = ishft(ishft(1,NN)-1, gw*NN)

    !this rank's terms of the pair: j = j0, j0+nprocs, ... (mod(qbase+j,nprocs)==procid)
    qbase = (pair_idx-1)*nterms - 1
    j0    = 1 + modulo(procid - qbase - 1, nprocs)
    nown  = 0
    if (j0 <= nterms) nown = (nterms - j0)/nprocs + 1
    nit   = (nown + GG_NG - 1)/GG_NG

    accHt = 0.0_wp; accSt = 0.0_wp
    do d = 0, ND
      accH(d) = 0.0_wp; accS(d) = 0.0_wp
    enddo
    if (active) then
      do it = 0, nit-1
        o = (ig-1) + it*GG_NG
        if (o < nown) then
          jt = j0 + o*nprocs; wt = YHYCoeff(jt)
        else
          jt = j0; wt = 0.0_wp
        endif
        call syncwarp(gmask)                 !the previous term's shared reads are done
        do c = 1, NN
          pm(c) = perm(c,jt)
        enddo
        pli = perm(li,jt)
        sPm(ig,li) = pli
        s1 = 1; s2 = 1
        do c = 1, NN
          if (pm(c) == ml)  s1 = c
          if (pm(c) == mml) s2 = c
        enddo

        !R = inv(tAkl), tAkl = Ak + P'*Al*P, by Gauss-Jordan elimination in place: lane li holds row
        !li (rw); step k publishes the pivot row (double-buffered in sPv, so one syncwarp per step)
        !and every lane eliminates column k from its row. tAkl is SPD, so no pivoting is needed and
        !det(tAkl) is the product of the pivots. R is symmetrized at the end ((R+R')/2): the code
        !below reads R(i,j) and R(j,i) interchangeably.
        do c = 1, NN
          rw(c) = sAk(li,c) + sAl(pli,pm(c))
        enddo
        det = ONE
        do k = 1, NN
          kb = 2 - mod(k,2)
          if (li == k) then
            do c = 1, NN
              sPv(ig,c,kb) = rw(c)
            enddo
          endif
          call syncwarp(gmask)
          pv  = sPv(ig,k,kb)
          det = det*pv
          rp  = ONE/pv
          if (li == k) then
            sc = rp; fr = 0.0_wp; t = rp
          else
            sc = ONE; fr = rw(k)*rp; t = -rw(k)*rp
          endif
          do c = 1, NN
            rw(c) = sc*rw(c) - fr*sPv(ig,c,kb)
          enddo
          rw(k) = t
        enddo
        do c = 1, NN
          sR(ig,li,c) = rw(c)
        enddo
        call syncwarp(gmask)
        do c = 1, NN
          if (c /= li) rw(c) = ONEHALF*(rw(c) + sR(ig,c,li))
        enddo
        call syncwarp(gmask)                 !everyone has read the unsymmetrized rows
        do c = 1, NN
          sR(ig,li,c) = rw(c)
        enddo
        call syncwarp(gmask)

        tau3   = sR(ig,mk,s1)
        tau33  = sR(ig,mmk,s2)
        tau333 = sR(ig,mk,s2)
        tau334 = sR(ig,mmk,s1)
        m   = tau3*tau33 + tau333*tau334
        t   = FOUR*det*sqrt(det)
        Skl = Glob_PiRaised3n2*m/t
        vi = sR(ig,li,mk); wi = sR(ig,li,mmk); ui = sR(ig,li,s1); bi = sR(ig,li,s2)

        !row li of K = R*Y, Y(c,j) = (Al*M)(perm(c),perm(j)); tau1 = tr(K*Ak); rows m_k, mm_k kept
        do j = 1, NN
          t = 0.0_wp
          do c = 1, NN
            t = t + rw(c)*sAMl(pm(c),pm(j))
          enddo
          kr(j) = t
        enddo
        t = 0.0_wp
        do c = 1, NN
          t = t + kr(c)*sAk(c,li)
        enddo
        sRd(ig,li,1) = t
        if (li == mk) then
          do c = 1, NN
            sV(ig,c,KV) = kr(c)
          enddo
        endif
        if (li == mmk) then
          do c = 1, NN
            sV(ig,c,KW) = kr(c)
          enddo
        endif
        call syncwarp(gmask)
        tau1 = 0.0_wp
        do i = 1, NN
          tau1 = tau1 + sRd(ig,i,1)
        enddo
        t1 = 0.0_wp; t2 = 0.0_wp
        do j = 1, NN
          t1 = t1 + sV(ig,j,KV)*sAk(j,li)
          t2 = t2 + sV(ig,j,KW)*sAk(j,li)
        enddo
        sRd(ig,li,2) = t1*ui
        sRd(ig,li,3) = t2*bi
        sRd(ig,li,4) = t1*bi
        sRd(ig,li,5) = t2*ui
        call syncwarp(gmask)
        tau2 = 0.0_wp; tau22 = 0.0_wp; tau223 = 0.0_wp; tau224 = 0.0_wp
        do i = 1, NN
          tau2   = tau2   + sRd(ig,i,2)
          tau22  = tau22  + sRd(ig,i,3)
          tau223 = tau223 + sRd(ig,i,4)
          tau224 = tau224 + sRd(ig,i,5)
        enddo
        h   = tau3*tau22 + tau33*tau2 + tau333*tau224 + tau334*tau223
        Tkl = Skl*(SIX*tau1 + FOUR*h/m)

        !potential energy and the weights of its gradient. Lane li evaluates the diagonal term li
        !and the pairs (li, li+d mod nn), d = 1..nn/2 (for even nn the d = nn/2 pairs only from the
        !lanes li <= nn/2), so every pair is evaluated once, in the orientation (min,max) of
        !MatrixElementsHSPerm_RG_2D. A pair's Cmat entry and dv increments reach its other lane
        !through sV; each lane assembles its own row of Cmat (in sW, free until W is formed) and
        !its own dv entries. One division per term (1/m) and one per diagonal term or pair (1/e1).
        t3m = ONETHIRD/m
        rm  = ONE/m
        tq  = Skl*(TWO/Glob_SqrtPi)
        rii = sR(ig,li,li)
        e1  = rii
        se1 = sqrt(e1); r1 = ONE/e1; rs = se1*r1
        ta = vi*ui; tb = wi*bi; tc = vi*bi; td = wi*ui
        et = ta*tb + tc*td
        tn = tau3*tb + tau33*ta + tau333*td + tau334*tc
        t  = tq*(ONE-ONETHIRD*tn*(rm*r1) + ONEFIFTH*et*(rm*r1*r1))*rs
        ch = sCh(li,0)
        vp = ch*t
        c1w = ch*(TWO/Glob_SqrtPi)*(r1*rs)
        t5m = ONEFIFTH*(r1*rm)
        cdg  = c1w*(ONE+(et*r1-tn)*(r1*rm))
        sigK = c1w*(ONEFIFTH*et*r1-ONETHIRD*tn)*(rm*rm)
        sig1 = c1w*t3m*ta
        sig2 = c1w*t3m*tb
        sig5 = c1w*t3m*tc
        sig6 = c1w*t3m*td
        w1c = c1w*(t3m*tau3-t5m*ta)
        w2c = c1w*(t3m*tau33-t5m*tb)
        w5c = c1w*(t3m*tau333-t5m*tc)
        w6c = c1w*(t3m*tau334-t5m*td)
        dv1v = w2c*vi + w5c*wi
        dv2v = w1c*wi + w6c*vi
        dv3v = w2c*ui + w6c*bi
        dv4v = w1c*bi + w5c*ui
        do d = 1, ND                           !the pairs this lane owns
          if ((2*d == NN) .and. (li > d)) cycle
          cj = li + d
          if (cj > NN) cj = cj - NN
          if (li < cj) then
            e1 = rii + sR(ig,cj,cj); ch = sCh(li,cj); sg = ONE
          else
            e1 = sR(ig,cj,cj) + rii; ch = sCh(cj,li); sg = -ONE
          endif
          e1  = e1 - sR(ig,cj,li) - sR(ig,cj,li)
          se1 = sqrt(e1); r1 = ONE/e1; rs = se1*r1
          alv = sg*(vi - sR(ig,cj,mk))
          alb = sg*(wi - sR(ig,cj,mmk))
          gav = sg*(ui - sR(ig,cj,s1))
          gab = sg*(bi - sR(ig,cj,s2))
          ta = alv*gav; tb = alb*gab; tc = alv*gab; td = alb*gav
          et = ta*tb + tc*td
          tn = tau3*tb + tau33*ta + tau333*td + tau334*tc
          t  = tq*(ONE-ONETHIRD*tn*(rm*r1) + ONEFIFTH*et*(rm*r1*r1))*rs
          vp = vp + ch*t
          c1w = ch*(TWO/Glob_SqrtPi)*(r1*rs)
          t5m = ONEFIFTH*(r1*rm)
          t4  = c1w*(ONE+(et*r1-tn)*(r1*rm))
          sigK = sigK + c1w*(ONEFIFTH*et*r1-ONETHIRD*tn)*(rm*rm)
          sig1 = sig1 + c1w*t3m*ta
          sig2 = sig2 + c1w*t3m*tb
          sig5 = sig5 + c1w*t3m*tc
          sig6 = sig6 + c1w*t3m*td
          w1c = c1w*(t3m*tau3-t5m*ta)
          w2c = c1w*(t3m*tau33-t5m*tb)
          w5c = c1w*(t3m*tau333-t5m*tc)
          w6c = c1w*(t3m*tau334-t5m*td)
          pp1 = w2c*alv+w5c*alb
          pp2 = w1c*alb+w6c*alv
          pp3 = w2c*gav+w6c*gab
          pp4 = w1c*gab+w5c*gav
          cdg = cdg + t4                       !Cmat(a,a), (b,b) += t4; (a,b), (b,a) -= t4
          sW(ig,li,cj) = -t4
          dv1v = dv1v + sg*pp1                 !dv(a) += pp, dv(b) -= pp
          dv2v = dv2v + sg*pp2
          dv3v = dv3v + sg*pp3
          dv4v = dv4v + sg*pp4
          c = GG_PT + 5*(d-1)
          sV(ig,li,c+1) = t4;  sV(ig,li,c+2) = pp1; sV(ig,li,c+3) = pp2
          sV(ig,li,c+4) = pp3; sV(ig,li,c+5) = pp4
        enddo
        call syncwarp(gmask)
        do d = 1, ND                           !the pairs (li-d, li) owned by lane li-d
          cj = li - d
          if (cj < 1) cj = cj + NN
          if ((2*d == NN) .and. (cj > d)) cycle
          c  = GG_PT + 5*(d-1)
          t4 = sV(ig,cj,c+1)
          cdg = cdg + t4
          sW(ig,li,cj) = -t4
          sg = ONE
          if (li > cj) sg = -ONE
          dv1v = dv1v + sg*sV(ig,cj,c+2)
          dv2v = dv2v + sg*sV(ig,cj,c+3)
          dv3v = dv3v + sg*sV(ig,cj,c+4)
          dv4v = dv4v + sg*sV(ig,cj,c+5)
        enddo
        do c = 1, NN                           !own row of Cmat: written by this lane only
          cmr(c) = 0.0_wp
          if (c /= li) cmr(c) = sW(ig,li,c)
        enddo
        call syncwarp(gmask)                   !the other lanes have read the pair slots of sV
        sRd(ig,li,6)  = vp
        sRd(ig,li,7)  = sigK
        sRd(ig,li,8)  = sig1
        sRd(ig,li,9)  = sig2
        sRd(ig,li,10) = sig5
        sRd(ig,li,11) = sig6
        sV(ig,li,DV1) = dv1v; sV(ig,li,DV2) = dv2v; sV(ig,li,DV3) = dv3v; sV(ig,li,DV4) = dv4v
        call syncwarp(gmask)
        Vkl = 0.0_wp; sigK = 0.0_wp; sig1 = 0.0_wp; sig2 = 0.0_wp; sig5 = 0.0_wp; sig6 = 0.0_wp
        do i = 1, NN
          Vkl  = Vkl  + sRd(ig,i,6)
          sigK = sigK + sRd(ig,i,7)
          sig1 = sig1 + sRd(ig,i,8)
          sig2 = sig2 + sRd(ig,i,9)
          sig5 = sig5 + sRd(ig,i,10)
          sig6 = sig6 + sRd(ig,i,11)
        enddo
        Hkl = Tkl + Vkl
        if (li == 1) then
          accHt = accHt + wt*Hkl
          accSt = accSt + wt*Skl
        endif

        !py = inv*dy with the rank-one sigma terms folded into puv, pub; u3 = Ak*inv*vl, u33
        puvi = 0.0_wp; pubi = 0.0_wp; pvki = 0.0_wp; pwki = 0.0_wp
        do c = 1, NN
          puvi = puvi + rw(c)*sV(ig,c,DV1)
          pubi = pubi + rw(c)*sV(ig,c,DV2)
          pvki = pvki + rw(c)*sV(ig,c,DV3)
          pwki = pwki + rw(c)*sV(ig,c,DV4)
        enddo
        sig1 = sig1 + sigK*tau3
        sig2 = sig2 + sigK*tau33
        sig5 = sig5 + sigK*tau333
        sig6 = sig6 + sigK*tau334
        puvi = puvi + sig2*vi + sig5*wi
        pubi = pubi + sig1*wi + sig6*vi
        t1 = 0.0_wp; t2 = 0.0_wp
        do j = 1, NN
          t1 = t1 + sAk(li,j)*sR(ig,j,s1)
          t2 = t2 + sAk(li,j)*sR(ig,j,s2)
        enddo
        sV(ig,li,PUV) = puvi; sV(ig,li,PUB) = pubi; sV(ig,li,PVK) = pvki; sV(ig,li,PWK) = pwki
        sV(ig,li,U3)  = t1;   sV(ig,li,U33) = t2
        f4m  = FOUR*rm
        f4hm = f4m*h*rm

        do side = 1, 2
          if ((side == 2) .and. (.not.gl)) exit
          call syncwarp(gmask)               !u3/py visible; side 1's reads of sW/sV done
          !q1..q4 (row li), as in MatrixElementsHSPerm_RG_2D
          t1 = 0.0_wp; t2 = 0.0_wp; t3 = 0.0_wp; t4 = 0.0_wp
          if (side == 1) then
            do j = 1, NN
              t1 = t1 + sAl(pli,pm(j))*sV(ig,j,KV)
              t2 = t2 + sAl(pli,pm(j))*sV(ig,j,KW)
              t3 = t3 + sAMl(pli,pm(j))*sV(ig,j,U3)
              t4 = t4 + sAMl(pli,pm(j))*sV(ig,j,U33)
            enddo
          else
            do j = 1, NN
              t1 = t1 + sAMk(li,j)*sV(ig,j,U3)
              t2 = t2 + sAMk(li,j)*sV(ig,j,U33)
              t3 = t3 + sAk(li,j)*sV(ig,j,KV)
              t4 = t4 + sAk(li,j)*sV(ig,j,KW)
            enddo
          endif
          sV(ig,li,Q1) = t1; sV(ig,li,Q2) = t2; sV(ig,li,Q3) = t3; sV(ig,li,Q4) = t4
          !row li of W = (12*X + Cmat)*R
          do c = 1, NN
            if (side == 1) then
              t = 12.0_wp*sAMAl(pli,pm(c))
            else
              t = 12.0_wp*sAMAk(li,c)
            endif
            if (c == li) then
              br(c) = t + cdg
            else
              br(c) = t + cmr(c)
            endif
          enddo
          do j = 1, NN
            t = 0.0_wp
            do c = 1, NN
              t = t + br(c)*sR(ig,c,j)
            enddo
            sW(ig,j,li) = t                  !transposed: the Z loop reads columns of W
          enddo
          call syncwarp(gmask)
          u1i = 0.0_wp; u11i = 0.0_wp; u2i = 0.0_wp; u22i = 0.0_wp
          do c = 1, NN
            u1i  = u1i  + rw(c)*sV(ig,c,Q1)
            u11i = u11i + rw(c)*sV(ig,c,Q2)
            u2i  = u2i  + rw(c)*sV(ig,c,Q3)
            u22i = u22i + rw(c)*sV(ig,c,Q4)
          enddo
          sV(ig,li,U1) = u1i; sV(ig,li,U11) = u11i; sV(ig,li,U2) = u2i; sV(ig,li,U22) = u22i
          call syncwarp(gmask)
          !Z entries (li, li+d mod nn), d = 0..nn/2; for even nn the d = nn/2 pairs once
          do d = 0, ND
            if ((2*d == NN) .and. (li > d)) cycle
            cc = li + d
            if (cc > NN) cc = cc - NN
            t = 0.0_wp
            do c = 1, NN
              t = t + rw(c)*sW(ig,cc,c)
            enddo
            uj = sR(ig,cc,s1); bj = sR(ig,cc,s2); vj = sR(ig,cc,mk); wj = sR(ig,cc,mmk)
            kll = bi*wj*tau3 + ui*vj*tau33 + ui*wj*tau333 + bi*vj*tau334 &
                + bj*wi*tau3 + uj*vi*tau33 + uj*wi*tau333 + bj*vi*tau334
            gg  = -bi*wj*tau2 - ui*vj*tau22 - ui*wj*tau223 - bi*vj*tau224 &
                  -bj*wi*tau2 - uj*vi*tau22 - uj*wi*tau223 - bj*vi*tau224
            tf  = THREE*sR(ig,cc,li) + kll*rm
            if (side == 1) then
              zz = tau33*(ui*sV(ig,cc,U1)+u1i*uj-u2i*vj-vi*sV(ig,cc,U2)) &
                 + tau3*(bi*sV(ig,cc,U11)+u11i*bj-u22i*wj-wi*sV(ig,cc,U22)) &
                 + tau333*(ui*sV(ig,cc,U11)+u11i*uj-u2i*wj-wi*sV(ig,cc,U2)) &
                 + tau334*(bi*sV(ig,cc,U1)+u1i*bj-u22i*vj-vi*sV(ig,cc,U22))
            else
              zz = tau33*(u1i*vj+vi*sV(ig,cc,U1)-ui*sV(ig,cc,U2)-u2i*uj) &
                 + tau3*(u11i*wj+wi*sV(ig,cc,U11)-bi*sV(ig,cc,U22)-u22i*bj) &
                 + tau333*(u1i*wj+wi*sV(ig,cc,U1)-ui*sV(ig,cc,U22)-u22i*uj) &
                 + tau334*(u11i*vj+vi*sV(ig,cc,U11)-bi*sV(ig,cc,U2)-u2i*bj)
            endif
            zz = t + f4hm*kll + f4m*(gg+zz) &
               + puvi*uj + ui*sV(ig,cc,PUV) + pubi*bj + bi*sV(ig,cc,PUB) &
               + pvki*vj + vi*sV(ig,cc,PVK) + pwki*wj + wi*sV(ig,cc,PWK)
            if (side == 1) then
              accH(d) = accH(d) + wt*(Skl*zz - Hkl*tf)
              accS(d) = accS(d) - wt*Skl*tf
            else
              pc = sPm(ig,cc)
              p  = PackedIndex_RG_2D(max(pli,pc), min(pli,pc))
              sXl(ig,p)     = sXl(ig,p)     + wt*(Skl*zz - Hkl*tf)
              sXl(ig,NNP+p) = sXl(ig,NNP+p) - wt*Skl*tf
            endif
          enddo
        enddo
      enddo

      if (li == 1) then
        istat = atomicadd(sH, accHt)
        istat = atomicadd(sS, accSt)
      endif
      do d = 0, ND
        if ((2*d == NN) .and. (li > d)) cycle
        cc = li + d
        if (cc > NN) cc = cc - NN
        p = PackedIndex_RG_2D(max(li,cc), min(li,cc))
        istat = atomicadd(sXk(p), accH(d))
        istat = atomicadd(sXk(NNP+p), accS(d))
      enddo
    endif
    call syncthreads()
    if (gl) then
      do q = tid, 2*NNP, blockDim%x
        t = 0.0_wp
        do i = 1, GG_NG
          t = t + sXl(i,q)
        enddo
        sXb(q) = t
      enddo
      call syncthreads()
    endif

    if (tid==1) then
      Hout(pair_idx)=sH; Sout(pair_idx)=sS
    endif
    do q = tid, 2*NNP, blockDim%x
      Dkout((pair_idx-1)*2*NNP+q) = GradientEntryFromPacked_RG_2D(q, Lm(1,1,k0), sXk)
      if (gl) then
        Dlout((pair_idx-1)*2*NNP+q) = GradientEntryFromPacked_RG_2D(q, Lm(1,1,l0), sXb)
      else
        Dlout((pair_idx-1)*2*NNP+q) = 0.0_wp
      endif
    enddo
  end subroutine me_perm_grad_grp_kernel

  !Host launcher for the gradient build. Same as above: resident basis and
  !constants, so only the chunk's pair list moves in and the results move out.
  subroutine cuf_compute_matelem_deriv_batch(Kmax, k_list, l_list, grad_l_flag, &
      npairs, nterms, n, np, nprocs, procid, Hout, Sout, Dkout, Dlout)
    integer,  intent(in) :: Kmax, npairs, nterms, n, np, nprocs, procid
    integer,  intent(in) :: k_list(npairs), l_list(npairs), grad_l_flag(npairs)
    real(wp), intent(out):: Hout(npairs), Sout(npairs)
    real(wp), intent(out):: Dkout(2*np*npairs), Dlout(2*np*npairs)
    integer  :: npt2, blk

    npt2   = 2*np

    call cuda_check(cudaMemcpy(d_k,  k_list,      npairs), 'cuf_compute_matelem_deriv_batch: H2D k list')
    call cuda_check(cudaMemcpy(d_l,  l_list,      npairs), 'cuf_compute_matelem_deriv_batch: H2D l list')
    call cuda_check(cudaMemcpy(d_gl, grad_l_flag, npairs), 'cuf_compute_matelem_deriv_batch: H2D grad flags')

    blk = min(nterms, CUF_BLK)
    if (Glob_YHYArePerms) then
      call me_perm_grad_grp_kernel<<<npairs, GG_BLK>>>(d_Lm, d_Am, d_AMm, d_AMAm, d_im, d_imm, Kmax, &
          d_k, d_l, d_gl, d_perm, d_coeff, nterms, nprocs, procid, d_H, d_S, d_Dk, d_Dl)
    else
      call me_grad_kernel<<<npairs, blk>>>(d_Lm, d_Am, d_im, d_imm, np, Kmax, d_k, d_l, d_gl, &
          d_YHY, d_coeff, nterms, n, nprocs, procid, &
          d_H, d_S, d_Dk, d_Dl)
    endif
    call cuda_check(cudaGetLastError(),      'cuf_compute_matelem_deriv_batch: grad kernel launch')
    call cuda_check(cudaDeviceSynchronize(), 'cuf_compute_matelem_deriv_batch: grad kernel execution')

    call cuda_check(cudaMemcpy(Hout,  d_H,  npairs),      'cuf_compute_matelem_deriv_batch: D2H H')
    call cuda_check(cudaMemcpy(Sout,  d_S,  npairs),      'cuf_compute_matelem_deriv_batch: D2H S')
    call cuda_check(cudaMemcpy(Dkout, d_Dk, npt2*npairs), 'cuf_compute_matelem_deriv_batch: D2H Dk')
    call cuda_check(cudaMemcpy(Dlout, d_Dl, npt2*npairs), 'cuf_compute_matelem_deriv_batch: D2H Dl')
  end subroutine cuf_compute_matelem_deriv_batch

  !Device lifecycle. gpu_init selects device = node-local-rank % nGPUs and returns
  !.false. (does NOT abort) on any failure, so the caller decides collectively.
  logical function gpu_init(local_rank)
    integer, intent(in)  :: local_rank
    integer :: ndev, dev, istat
    type(cudaDeviceProp) :: prop
    gpu_init = .false.
    istat = cudaGetDeviceCount(ndev)
    if ((istat /= cudaSuccess) .or. (ndev <= 0)) then
      write(*,'(1x,a,i0,a)') 'gpu_init: rank ',Glob_ProcID,' found no CUDA device'
      return
    endif
    dev   = mod(local_rank, ndev)
    istat = cudaSetDevice(dev)                  ; if (istat /= cudaSuccess) return
    istat = cudaGetDeviceProperties(prop, dev)  ; if (istat /= cudaSuccess) return
    write(*,'(1x,a,i0,a,i0,a,i0,a,a)') 'gpu_init: rank ',Glob_ProcID, &
        ' (node-local ',local_rank,') -> device ',dev,' ',trim(prop%name)
    gpu_init = .true.
  end function gpu_init

  subroutine gpu_finalize()
    integer :: istat
  !Release application-owned device and host buffers at shutdown.
  !Called once at shutdown (main, before MPI_FINALIZE).
    if (.not. ctx_ready) return
    if (eig_created) then
      istat = cusolverDnDestroy(eig_hdl)
      eig_created = .false.
    endif
    if (allocated(dA)) deallocate(dA)
    if (allocated(dB)) deallocate(dB)
    if (allocated(dW)) deallocate(dW)
    if (allocated(dwork)) deallocate(dwork)
    if (allocated(dinfo)) deallocate(dinfo)
    if (allocated(hA)) deallocate(hA)
    if (allocated(hB)) deallocate(hB)
    eig_cap_n=0; eig_cap_work=0
    !persistent matrix-element workspace
    if (allocated(d_Lm))  deallocate(d_Lm, d_Am, d_AMm, d_AMAm, d_par, d_im, d_imm)
    if (allocated(d_perm)) deallocate(d_perm)
    if (allocated(d_YHY)) deallocate(d_YHY, d_coeff)
    if (allocated(d_k))   deallocate(d_k, d_l, d_gl, d_H, d_S)
    if (allocated(d_Dk))  deallocate(d_Dk, d_Dl)
    if (allocated(im))    deallocate(im, imm)
    cap_basis=0; cap_pairs=0; cap_grad=0; cap_terms=0; consts_ready=.false.
    !method-I mirror
    if (la_created) then
      istat = cublasDestroy(la_hdl)
      la_created = .false.
    endif
    if (allocated(la_M))    deallocate(la_M, la_B, la_L, la_invD, la_v, la_w, la_x, la_t, la_err)
    if (allocated(la_buf))  deallocate(la_buf)
    if (allocated(la_hbuf)) deallocate(la_hbuf)
    if (allocated(la_P))    deallocate(la_sc, la_P, la_Q, la_Inv, la_InvT, la_Wb, la_Gb, la_flags, la_cnt)
    la_ld=0; la_valid=0; la_bufcap=0; la_ntq=0; la_ivalid=0
  end subroutine gpu_finalize

  subroutine gpu_dsygvx(jobz_vec, n, H, ldH, S, ldS, iwhich, eval, Z, info_out)
    integer  :: jobz_vec, n, ldH, ldS, iwhich, info_out
    real(wp) :: H(ldH,n), S(ldS,n), eval, Z(*)
    !Handle, device buffers and host staging are MODULE-scope + save (see top):
    !host staging is heap so it is NOT a K*K automatic array on the stack, and the
    !handle can be destroyed in gpu_finalize.
    integer  :: lwork, meig, jobz, uplo
    real(wp) :: hZ(n), hW1(1)    !hZ is a length-n vector (small), safe on the stack
    integer  :: hinfo(1)

    if (.not. eig_created) then
      call solver_check(cusolverDnCreate(eig_hdl), 0, 'gpu_dsygvx: cusolverDnCreate')
      allocate(dinfo(1)); eig_created = .true.
    endif
    if (n /= eig_cap_n) then
      if (allocated(dA)) deallocate(dA, dB, dW)
      if (allocated(hA)) deallocate(hA, hB)
      allocate(dA(n,n), dB(n,n), dW(n))
      allocate(hA(n,n), hB(n,n))       !exact leading dimension for cudaMemcpy
      eig_cap_n = n
    endif
    hA(1:n,1:n) = H(1:n,1:n)           !host de-stride (ld -> n), then explicit H2D
    hB(1:n,1:n) = S(1:n,1:n)
    call cuda_check(cudaMemcpy(dA, hA, n*n), 'gpu_dsygvx: H2D A')   !array-section device
    call cuda_check(cudaMemcpy(dB, hB, n*n), 'gpu_dsygvx: H2D B')   !assignment ICEs nvfortran

    jobz = CUSOLVER_EIG_MODE_NOVECTOR
    if (jobz_vec /= 0) jobz = CUSOLVER_EIG_MODE_VECTOR
    uplo = CUBLAS_FILL_MODE_UPPER

    call solver_check(cusolverDnDsygvdx_bufferSize(eig_hdl, CUSOLVER_EIG_TYPE_1, jobz, &
        CUSOLVER_EIG_RANGE_I, uplo, n, dA, n, dB, n, 0.0_wp, 0.0_wp, &
        iwhich, iwhich, meig, dW, lwork), 0, 'gpu_dsygvx: Dsygvdx_bufferSize')
    if (lwork > eig_cap_work) then
      if (allocated(dwork)) deallocate(dwork)
      allocate(dwork(lwork)); eig_cap_work = lwork
    endif
    call solver_check(cusolverDnDsygvdx(eig_hdl, CUSOLVER_EIG_TYPE_1, jobz, &
        CUSOLVER_EIG_RANGE_I, uplo, n, dA, n, dB, n, 0.0_wp, 0.0_wp, &
        iwhich, iwhich, meig, dW, dwork, lwork, dinfo(1)), 0, 'gpu_dsygvx: Dsygvdx')
    call cuda_check(cudaDeviceSynchronize(), 'gpu_dsygvx: solve sync')

    call cuda_check(cudaMemcpy(hinfo, dinfo, 1), 'gpu_dsygvx: D2H info')
    info_out = hinfo(1)
    !Return numerical failures to the existing G-method recovery path.
    !API/status failures still abort in solver_check.
    if (info_out /= 0) return
    if (meig < 1) then
      info_out = -999
      return
    endif
    call cuda_check(cudaMemcpy(hW1, dW, 1), 'gpu_dsygvx: D2H eigenvalue')
    eval = hW1(1)               !selected eigenvalue (first of meig)
    if (jobz_vec /= 0) then
      call cuda_check(cudaMemcpy(hZ, dA, n), 'gpu_dsygvx: D2H eigenvector')
      Z(1:n) = hZ(1:n)          !first column of A (the eigenvector)
    endif
  end subroutine gpu_dsygvx


  ! ==========================================================================
  !  (3) METHOD-I EIGENSOLVE ON THE GPU  (see the comment at la_valid)
  ! ==========================================================================

  subroutine blas_check(istat, ctx)
  !Abort the whole job if a cuBLAS call failed.
    integer,      intent(in) :: istat
    character(*), intent(in) :: ctx
    integer :: ierr
    if (istat == CUBLAS_STATUS_SUCCESS) return
    write(*,'(1x,a)')        '================ cuBLAS FATAL ==============='
    write(*,'(1x,a,i0,a,a)') 'rank ',Glob_ProcID,'  context: ',trim(ctx)
    write(*,'(1x,a,i0)')     'cublas status ',istat
    write(*,'(1x,a)')        '============================================='
    flush(6)
    call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
  end subroutine blas_check

  subroutine la_prepare(ld)
  !Create the cuBLAS handle once; (re)allocate the mirror when the host leading
  !dimension changes (a reallocated basis), which also invalidates it.
    integer, intent(in) :: ld
    if (.not.la_created) then
      call blas_check(cublasCreate(la_hdl), 'la_prepare: cublasCreate')
      la_created = .true.
    endif
    if (ld /= la_ld) then
      if (allocated(la_M)) deallocate(la_M, la_B, la_L, la_invD, la_v, la_w, la_x, la_t, la_err)
      allocate(la_M(ld,ld), la_B(ld,ld), la_L(ld,ld))
      allocate(la_invD(ld), la_v(ld), la_w(ld), la_x(ld), la_t(ld), la_err(1))
      !kernel scratch: symv partial sums, diagonal-block inverses, LDLTF panels
      if (allocated(la_P)) deallocate(la_sc, la_P, la_Q, la_Inv, la_InvT, la_Wb, la_Gb, la_flags, la_cnt)
      la_ntq = (ld+LA_NB-1)/LA_NB
      allocate(la_sc(8), la_P(ld, la_ntq), la_Q(LA_NB, la_ntq, (la_ntq+LA_SYCH-1)/LA_SYCH))
      allocate(la_Inv(LA_NB, LA_NB, la_ntq), la_InvT(LA_NB, LA_NB, la_ntq))
      allocate(la_Wb(ld, LA_NB), la_Gb(LA_NB, LA_NB), la_flags(la_ntq), la_cnt(1))
      la_flags = 0
      la_cnt = 0
      la_ivalid = 0
      la_ld = ld
      la_valid = 0
    endif
  end subroutine la_prepare

  subroutine la_upload_rows(A, dA, ld, d, n)
  !Copy A(d:n, 1:d-1) (the strided part of the trailing region: rows d..n of
  !the leading columns) to the device: pack on the host, one copy, scatter.
    integer,  intent(in) :: ld, d, n
    real(wp), intent(in) :: A(ld,*)
    real(wp), device     :: dA(ld,*)
    integer :: r, c, j, cnt
    r = n-d+1; c = d-1; cnt = r*c
    if (cnt <= 0) return
    if (cnt > la_bufcap) then
      if (allocated(la_buf))  deallocate(la_buf)
      if (allocated(la_hbuf)) deallocate(la_hbuf)
      allocate(la_buf(cnt), la_hbuf(cnt))
      la_bufcap = cnt
    endif
    do j = 1, c
      la_hbuf((j-1)*r+1:j*r) = A(d:n, j)
    enddo
    call cuda_check(cudaMemcpy(la_buf, la_hbuf, cnt), 'la_upload_rows: H2D')
    call la_scatter_kernel<<<(cnt+255)/256, 256>>>(dA, ld, la_buf, r, c, d)
    call cuda_check(cudaGetLastError(), 'la_upload_rows: scatter launch')
  end subroutine la_upload_rows

  attributes(global) subroutine la_scatter_kernel(A, ld, buf, r, c, d)
  !A(d+i-1, j) = buf(i,j), i=1..r, j=1..c
    integer, value :: ld, r, c, d
    real(wp) :: A(ld,*), buf(*)
    integer  :: idx, i, j
    idx = (blockIdx%x-1)*blockDim%x + threadIdx%x
    if (idx > r*c) return
    j = (idx-1)/r + 1
    i = idx - (j-1)*r
    A(d+i-1, j) = buf(idx)
  end subroutine la_scatter_kernel

  attributes(global) subroutine ldl_finish_kernel(A, L, ld, invD, i, err)
  !Last step of one row of LDLTF (linalg.f90, unblocked path). On entry
  !A(1:i-1,i) holds y with U'y = A(i,1:i-1). On exit A(1:i-1,i) = y*invD,
  !the same values in row i of L (L=U'), invD(i) = 1/(A(i,i) - sum y*y*invD);
  !err(1)=i marks a zero pivot, as the host's ErrorCode=1. One block; the sum
  !is a fixed-order tree, so the result is reproducible run to run.
    integer, value :: ld, i
    real(wp) :: A(ld,*), L(ld,*), invD(*)
    integer  :: err(*)
    real(wp), shared :: red(LA_RED)
    integer  :: q, t, h
    real(wp) :: s, y, wq
    if (err(1) /= 0) return
    t = threadIdx%x
    s = 0.0_wp
    do q = t, i-1, LA_RED
      y  = A(q,i)
      wq = y*invD(q)
      s  = s + y*wq
      A(q,i) = wq
      L(i,q) = wq
    enddo
    red(t) = s
    call syncthreads()
    h = LA_RED/2
    do while (h >= 1)
      if (t <= h) red(t) = red(t) + red(t+h)
      call syncthreads()
      h = h/2
    enddo
    if (t == 1) then
      s = A(i,i) - red(1)
      if (s == 0.0_wp) then
        err(1) = i
      else
        invD(i) = 1.0_wp/s
      endif
    endif
  end subroutine ldl_finish_kernel

  attributes(global) subroutine vmul_kernel(n, x, d)
  !x = x*d elementwise (the D^-1 step of LDLTS)
    integer, value :: n
    real(wp) :: x(*), d(*)
    integer  :: i
    i = (blockIdx%x-1)*blockDim%x + threadIdx%x
    if (i <= n) x(i) = x(i)*d(i)
  end subroutine vmul_kernel

  ! --------------------------------------------------------------------------
  !  Method-I kernels
  !  One sweep over a K x K triangle is the unit of cost: cuBLAS dsymv/dtrsv
  !  stream it at ~1/3 of HBM bandwidth (H100: ~1.1 of 3.1 TB/s). These read
  !  each element once at 1.4-2.3 TB/s, and the first factorization of a step
  !  (k=1) runs blocked (BLAS-3) instead of one dtrsv per row.
  ! --------------------------------------------------------------------------

  attributes(global) subroutine ii_post_kernel(n, x, v, t, sc)
  !One block: the vector tail of one inverse iteration, in the same steps and per-element
  !operation order as the cuBLAS sequence it replaces (only the reductions differ):
  !  t1 = |x(imax)| (imax = first index of max |x|, cuBLAS idamax rule); x = x*(1/t1)
  !  tc = (x.v)/(v.v); t = x + (-tc)*v; NormOfDiff = ||t||_2 / sqrt(x.x)
  !sc(1)=t1, sc(2)=NormOfDiff, sc(3)=tc, sc(4)=||t||, sc(5)=x.x
    integer, value :: n
    real(wp) :: x(*), v(*), t(*), sc(*)
    real(wp), shared :: rv(LA_PB), rw(LA_PB)
    integer,  shared :: ri(LA_PB)
    real(wp), shared :: s_t1, s_tc
    integer  :: tid, i, h, bi
    real(wp) :: bv, ax, sa, sb, c, inv
    tid = threadIdx%x
    bv = -1.0_wp; bi = n+1
    do i = tid, n, LA_PB
      ax = abs(x(i))
      if (ax > bv) then
        bv = ax; bi = i
      endif
    enddo
    rv(tid) = bv; ri(tid) = bi
    call syncthreads()
    h = LA_PB/2
    do while (h >= 1)
      if (tid <= h) then
        if ((rv(tid+h) > rv(tid)) .or. ((rv(tid+h) == rv(tid)) .and. (ri(tid+h) < ri(tid)))) then
          rv(tid) = rv(tid+h); ri(tid) = ri(tid+h)
        endif
      endif
      call syncthreads()
      h = h/2
    enddo
    if (tid == 1) s_t1 = abs(x(ri(1)))
    call syncthreads()
    inv = 1.0_wp/s_t1
    sa = 0.0_wp; sb = 0.0_wp
    do i = tid, n, LA_PB
      c = x(i)*inv
      x(i) = c
      sa = sa + c*v(i)
      sb = sb + v(i)*v(i)
    enddo
    rv(tid) = sa; rw(tid) = sb
    call syncthreads()
    h = LA_PB/2
    do while (h >= 1)
      if (tid <= h) then
        rv(tid) = rv(tid) + rv(tid+h)
        rw(tid) = rw(tid) + rw(tid+h)
      endif
      call syncthreads()
      h = h/2
    enddo
    if (tid == 1) s_tc = rv(1)/rw(1)
    call syncthreads()
    sa = 0.0_wp; sb = 0.0_wp
    do i = tid, n, LA_PB
      c = x(i) + (-s_tc)*v(i)
      t(i) = c
      sa = sa + c*c
      sb = sb + x(i)*x(i)
    enddo
    call syncthreads()
    rv(tid) = sa; rw(tid) = sb
    call syncthreads()
    h = LA_PB/2
    do while (h >= 1)
      if (tid <= h) then
        rv(tid) = rv(tid) + rv(tid+h)
        rw(tid) = rw(tid) + rw(tid+h)
      endif
      call syncthreads()
      h = h/2
    enddo
    if (tid == 1) then
      sc(1) = s_t1
      sc(2) = sqrt(rv(1))/sqrt(rw(1))
      sc(3) = s_tc
      sc(4) = sqrt(rv(1))
      sc(5) = rw(1)
    endif
  end subroutine ii_post_kernel

  attributes(global) subroutine bsymv_kernel(A, ld, n, v, P, ldp, Q, ntq)
  !y = A*v, A symmetric, lower triangle stored. Block (cb, ch): column panel cb (64 columns),
  !row tiles cb+ch*LA_SYCH .. +LA_SYCH-1. Each tile is read once: its row part goes to P(i,cb+1)
  !(one value per row and panel), its column part is summed over the work item into
  !Q(:,cb+1,ch+1). bsymv_reduce adds them in a fixed order. 256 threads: row tx of the tile,
  !columns ty, ty+4, ..., ty+60.
    integer, value :: ld, n, ldp, ntq
    real(wp) :: A(ld,*), v(*), P(ldp,*), Q(LA_NB,ntq,*)
    real(wp), shared :: s_p(LA_NB,4)
    real(wp), shared :: s_c(LA_NB,LA_NB)
    integer  :: tid, tx, ty, nt, cb, ch, rb, rblo, rbhi, mm, jj, i
    real(wp) :: ta(16), vc(16), ca(16), vr, racc, sacc
    tid = threadIdx%x
    tx = mod(tid-1, LA_NB) + 1
    ty = (tid-1)/LA_NB + 1
    nt = (n+LA_NB-1)/LA_NB
    cb = blockIdx%x - 1
    ch = blockIdx%y - 1
    rblo = cb + ch*LA_SYCH
    if (rblo > nt-1) return
    rbhi = min(rblo+LA_SYCH-1, nt-1)
    do mm = 1, 16
      jj = cb*LA_NB + ty + 4*(mm-1)
      vc(mm) = 0.0_wp
      if (jj <= n) vc(mm) = v(jj)
      ca(mm) = 0.0_wp
    enddo
    do rb = rblo, rbhi
      i = rb*LA_NB + tx
      do mm = 1, 16
        jj = cb*LA_NB + ty + 4*(mm-1)
        ta(mm) = 0.0_wp
        if ((i <= n) .and. (jj <= n)) then
          if ((rb > cb) .or. (i >= jj)) ta(mm) = A(i, jj)
        endif
      enddo
      vr = 0.0_wp
      if (i <= n) vr = v(i)
      racc = 0.0_wp
      do mm = 1, 16
        jj = cb*LA_NB + ty + 4*(mm-1)
        racc = racc + ta(mm)*vc(mm)
        if ((rb > cb) .or. (i > jj)) ca(mm) = ca(mm) + ta(mm)*vr
      enddo
      s_p(tx, ty) = racc
      call syncthreads()
      if ((ty == 1) .and. (i <= n)) P(i, cb+1) = ((s_p(tx,1) + s_p(tx,2)) + s_p(tx,3)) + s_p(tx,4)
      call syncthreads()
    enddo
    do mm = 1, 16
      s_c(tx, ty+4*(mm-1)) = ca(mm)
    enddo
    call syncthreads()
    if (tid <= LA_NB) then
      sacc = 0.0_wp
      do i = 1, LA_NB
        sacc = sacc + s_c(i, tid)
      enddo
      Q(tid, cb+1, ch+1) = sacc
    endif
  end subroutine bsymv_kernel

  attributes(global) subroutine bsymv_reduce(n, P, ldp, Q, ntq, y)
  !y(i) = sum over panels cb <= tile(i) of P(i,cb) + sum over work items of tile(i)'s own panel
    integer, value :: n, ldp, ntq
    real(wp) :: P(ldp,*), Q(LA_NB,ntq,*), y(*)
    integer  :: i, rb, tl, nt, cb, ch
    real(wp) :: sacc
    i = (blockIdx%x-1)*blockDim%x + threadIdx%x
    if (i > n) return
    nt = (n+LA_NB-1)/LA_NB
    rb = (i-1)/LA_NB
    tl = i - rb*LA_NB
    sacc = 0.0_wp
    do cb = 0, rb
      sacc = sacc + P(i, cb+1)
    enddo
    do ch = 0, (nt-1-rb)/LA_SYCH
      sacc = sacc + Q(tl, rb+1, ch+1)
    enddo
    y(i) = sacc
  end subroutine bsymv_reduce

  subroutine la_symv(A, lda, n, v, y)
    integer, intent(in) :: lda, n
    real(wp), device :: A(lda,*), v(*), y(*)
    type(dim3) :: grid
    integer :: nt
    nt = (n+LA_NB-1)/LA_NB
    grid = dim3(nt, (nt+LA_SYCH-1)/LA_SYCH, 1)
    call bsymv_kernel<<<grid, 256>>>(A, lda, n, v, la_P, la_ld, la_Q, la_ntq)
    call bsymv_reduce<<<(n+255)/256, 256>>>(n, la_P, la_ld, la_Q, la_ntq, y)
  end subroutine la_symv

  attributes(global) subroutine binv_kernel(L, ld, n, b0, Inv, InvT)
  !Diagonal block b = b0+blockIdx-1 (0-based) of the unit lower factor (strict lower part of L):
  !Inv(:,:,b+1) = its inverse, InvT = the transpose. Rows past n act as identity. 64 threads,
  !thread t: column t by forward substitution of L x = e_t.
    integer, value :: ld, n, b0
    real(wp) :: L(ld,*), Inv(LA_NB,LA_NB,*), InvT(LA_NB,LA_NB,*)
    real(wp), shared :: s_L(LA_NB,LA_NB)
    real(wp) :: xl(LA_NB)
    integer  :: b, i0, nr, t, j, r, q
    real(wp) :: sacc
    b = b0 + blockIdx%x - 1
    i0 = b*LA_NB
    nr = min(LA_NB, n-i0)
    t = threadIdx%x
    do j = 1, LA_NB
      s_L(t, j) = 0.0_wp
      if ((t > j) .and. (t <= nr)) s_L(t, j) = L(i0+t, i0+j)
    enddo
    call syncthreads()
    do r = 1, LA_NB
      xl(r) = 0.0_wp
    enddo
    xl(t) = 1.0_wp
    do r = t+1, nr
      sacc = 0.0_wp
      do q = t, r-1
        sacc = sacc + s_L(r,q)*xl(q)
      enddo
      xl(r) = -sacc
    enddo
    do r = 1, LA_NB
      Inv(r, t, b+1)  = xl(r)
      InvT(t, r, b+1) = xl(r)
    enddo
  end subroutine binv_kernel

  subroutine la_inv_update(m)
  !diagonal-block inverses valid for rows 1..m (rows past m of the last block: identity)
    integer, intent(in) :: m
    integer :: blo, bhi
    if (la_ivalid >= m) return
    blo = la_ivalid/LA_NB
    bhi = (m-1)/LA_NB
    call binv_kernel<<<bhi-blo+1, LA_NB>>>(la_L, la_ld, m, blo, la_Inv, la_InvT)
    la_ivalid = m
  end subroutine la_inv_update

  attributes(global) subroutine btrsv_kernel(A, lda, m, x, Inv, upper, flags, cnt, epoch)
  !Solve T*x = b in place for the m x m unit triangle T: upper=0 the strict lower part of A
  !(forward), upper=1 the strict upper part (backward). One 64-row block per thread block;
  !blocks take tickets in start order (so every block waited on is already running), stream
  !their off-diagonal tiles (two in flight) and wait only when a tile's x is not final yet:
  !flags(c+1)==epoch marks block c done, which implies all blocks it depended on are done.
  !x of up to LA_XCH ready tiles is copied to shared memory with ONE volatile load per thread.
  !The diagonal block is applied as its explicit inverse: Inv = la_Inv (lower) or la_InvT.
    integer, value :: lda, m, upper, epoch
    real(wp) :: A(lda,*), Inv(LA_NB,LA_NB,*)
    real(wp), volatile :: x(*)
    integer,  volatile :: flags(*)
    integer :: cnt(*)
    real(wp), shared :: s_p(LA_NB,4), s_r(LA_NB), s_x(LA_XCH*LA_NB)
    integer,  shared :: s_fl(32), s_q, s_nready, s_go, s_xlo, s_xhi
    integer  :: tid, tx, ty, nt, q, b, i0, nr, ndep, k, c, j0, jj, mm, kk, cc, l, nlead, col
    integer  :: hi, idx, off
    real(wp) :: acc, ta(16), tn(16), iv(16)
    tid = threadIdx%x
    tx = mod(tid-1, LA_NB) + 1
    ty = (tid-1)/LA_NB + 1
    nt = (m+LA_NB-1)/LA_NB
    if (tid == 1) then
      q = atomicadd(cnt(1), 1)
      if (q == nt-1) cnt(1) = 0          !last ticket of this launch: reset for the next one
      s_q = q
      s_nready = 0
      s_xlo = 1
      s_xhi = 0
    endif
    call syncthreads()
    q = s_q
    if (upper == 0) then
      b = q
      ndep = b
    else
      b = nt-1-q
      ndep = nt-1-b
    endif
    i0 = b*LA_NB
    nr = min(LA_NB, m-i0)
    do mm = 1, 16
      iv(mm) = Inv(tx, ty+4*(mm-1), b+1)
    enddo
    acc = 0.0_wp
    if (ndep > 0) then
      if (upper == 0) then
        c = 0
      else
        c = nt-1
      endif
      j0 = c*LA_NB
      do mm = 1, 16
        jj = j0 + ty + 4*(mm-1)
        ta(mm) = 0.0_wp
        if ((tx <= nr) .and. (jj <= m)) ta(mm) = A(i0+tx, jj)
      enddo
    endif
    do k = 1, ndep
      if (k < ndep) then                 !prefetch the next tile
        if (upper == 0) then
          cc = k
        else
          cc = nt-k-1
        endif
        do mm = 1, 16
          jj = cc*LA_NB + ty + 4*(mm-1)
          tn(mm) = 0.0_wp
          if ((tx <= nr) .and. (jj <= m)) tn(mm) = A(i0+tx, jj)
        enddo
      endif
      if (k > s_xhi) then
        call syncthreads()
        if (k > s_nready) then
          do
            if (tid <= 32) then
              kk = k + tid - 1
              s_fl(tid) = 0
              if (kk <= ndep) then
                if (upper == 0) then
                  cc = kk-1
                else
                  cc = nt-kk
                endif
                if (flags(cc+1) == epoch) s_fl(tid) = 1
              endif
            endif
            call syncthreads()
            if (tid == 1) then
              nlead = 0
              do l = 1, 32
                if (s_fl(l) == 0) exit
                nlead = nlead + 1
              enddo
              s_go = nlead
              if (nlead > 0) s_nready = k - 1 + nlead
            endif
            call syncthreads()
            if (s_go > 0) exit
          enddo
        endif
        call threadfence()
        hi = min(k+LA_XCH-1, s_nready)
        do idx = tid, (hi-k+1)*LA_NB, blockDim%x
          kk = k + (idx-1)/LA_NB
          if (upper == 0) then
            cc = kk-1
          else
            cc = nt-kk
          endif
          jj = cc*LA_NB + mod(idx-1, LA_NB) + 1
          s_x(idx) = 0.0_wp
          if (jj <= m) s_x(idx) = x(jj)
        enddo
        if (tid == 1) then
          s_xlo = k
          s_xhi = hi
        endif
        call syncthreads()
      endif
      off = (k - s_xlo)*LA_NB
      do mm = 1, 16
        acc = acc + ta(mm)*s_x(off + ty + 4*(mm-1))
      enddo
      do mm = 1, 16
        ta(mm) = tn(mm)
      enddo
    enddo
    s_p(tx, ty) = acc
    call syncthreads()
    if (tid <= LA_NB) then
      s_r(tid) = 0.0_wp
      if (tid <= nr) s_r(tid) = x(i0+tid) - (((s_p(tid,1) + s_p(tid,2)) + s_p(tid,3)) + s_p(tid,4))
    endif
    call syncthreads()
    acc = 0.0_wp
    do mm = 1, 16
      col = ty + 4*(mm-1)
      if (col <= nr) acc = acc + iv(mm)*s_r(col)
    enddo
    s_p(tx, ty) = acc
    call syncthreads()
    if (tid <= nr) then
      x(i0+tid) = ((s_p(tid,1) + s_p(tid,2)) + s_p(tid,3)) + s_p(tid,4)
      call threadfence()
    endif
    call syncthreads()
    if (tid == 1) then
      call threadfence()
      flags(b+1) = epoch
    endif
  end subroutine btrsv_kernel

  attributes(global) subroutine rowscale_kernel(Y, ld, p, nb, c0, invD, W, ldw)
  !W(q,c) = Y(q,c0+c-1)*invD(q), q=1..p, c=1..nb
    integer, value :: ld, p, nb, c0, ldw
    real(wp) :: Y(ld,*), invD(*), W(ldw,*)
    integer :: q, c
    q = (blockIdx%x-1)*blockDim%x + threadIdx%x
    c = blockIdx%y
    if ((q > p) .or. (c > nb)) return
    W(q, c) = Y(q, c0+c-1)*invD(q)
  end subroutine rowscale_kernel

  attributes(global) subroutine blkdiag_kernel(Mm, L, ld, invD, i0, nb, G, p, err)
  !Diagonal block rows/cols i0..i0+nb-1 of LDLTF: C = M(block) - G' (G = W'Y, the part of the
  !factor already applied), then right-looking LDL' of C in shared memory. Writes invD, the
  !block's U entries (upper part of Mm) and L entries; zero pivot -> err(1)=row, as the host.
    integer, value :: ld, i0, nb, p
    real(wp) :: Mm(ld,*), L(ld,*), invD(*), G(LA_NB,*)
    integer :: err(*)
    real(wp), shared :: s_C(LA_NB,LA_NB), s_l(LA_NB)
    real(wp), shared :: s_inv
    integer,  shared :: s_bad
    integer  :: t, r, c, j, idx, w
    real(wp) :: dj
    t = threadIdx%x
    if (err(1) /= 0) return
    do idx = t, LA_NB*LA_NB, blockDim%x
      c = (idx-1)/LA_NB + 1
      r = idx - (c-1)*LA_NB
      if ((r >= c) .and. (r <= nb)) then
        if (p > 0) then
          s_C(r,c) = Mm(i0-1+r, i0-1+c) - G(c,r)
        else
          s_C(r,c) = Mm(i0-1+r, i0-1+c)
        endif
      endif
    enddo
    call syncthreads()
    do j = 1, nb
      if (t == 1) then
        dj = s_C(j,j)
        if (dj == 0.0_wp) then
          s_bad = 1
          if (err(1) == 0) err(1) = i0-1+j
        else
          s_bad = 0
          s_inv = 1.0_wp/dj
          invD(i0-1+j) = s_inv
        endif
      endif
      call syncthreads()
      if (s_bad /= 0) return
      if (t <= nb-j) then
        r = j + t
        s_l(r) = s_C(r,j)*s_inv
        Mm(i0-1+j, i0-1+r) = s_l(r)
        L(i0-1+r, i0-1+j)  = s_l(r)
      endif
      call syncthreads()
      w = nb-j
      do idx = t, w*w, blockDim%x
        c = j + (idx-1)/w + 1
        r = j + mod(idx-1, w) + 1
        if (r >= c) s_C(r,c) = s_C(r,c) - s_C(r,j)*s_l(c)
      enddo
      call syncthreads()
    enddo
  end subroutine blkdiag_kernel

  subroutine la_blk_factor(k1, n, ld)
  !LDLTF rows k1..n by blocks of LA_NB rows (bordered form): for a block i0..i1 over the
  !factorized leading p=i0-1 rows, Y = L11^-1 M(i0:i1,1:p)', W = invD*Y (= the block's U
  !columns 1..p), G = W'Y, then the diagonal block from M - G'.
    integer, intent(in) :: k1, n, ld
    integer :: i0, i1, nbk, p
    type(dim3) :: grid
    do i0 = k1, n, LA_NB
      i1 = min(i0+LA_NB-1, n)
      nbk = i1-i0+1
      p = i0-1
      if (p > 0) then
        call blas_check(cublasDgeam(la_hdl, CUBLAS_OP_T, CUBLAS_OP_N, p, nbk, 1.0_wp, la_M(i0,1), ld, &
                                    0.0_wp, la_M(1,i0), ld, la_M(1,i0), ld), 'BLKF geam M')
        call blas_check(cublasDtrsm_v2(la_hdl, CUBLAS_SIDE_LEFT, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_N, &
                                       CUBLAS_DIAG_UNIT, p, nbk, 1.0_wp, la_L, ld, la_M(1,i0), ld), 'BLKF trsm')
        grid = dim3((p+255)/256, nbk, 1)
        call rowscale_kernel<<<grid, 256>>>(la_M, ld, p, nbk, i0, la_invD, la_Wb, ld)
        call blas_check(cublasDgemm_v2(la_hdl, CUBLAS_OP_T, CUBLAS_OP_N, nbk, nbk, p, 1.0_wp, la_Wb, ld, &
                                       la_M(1,i0), ld, 0.0_wp, la_Gb, LA_NB), 'BLKF gemm')
        call blas_check(cublasDgeam(la_hdl, CUBLAS_OP_N, CUBLAS_OP_N, p, nbk, 1.0_wp, la_Wb, ld, &
                                    0.0_wp, la_M(1,i0), ld, la_M(1,i0), ld), 'BLKF geam U')
        call blas_check(cublasDgeam(la_hdl, CUBLAS_OP_T, CUBLAS_OP_N, nbk, p, 1.0_wp, la_Wb, ld, &
                                    0.0_wp, la_L(i0,1), ld, la_L(i0,1), ld), 'BLKF geam L')
      endif
      call blkdiag_kernel<<<1, 256>>>(la_M, la_L, ld, la_invD, i0, nbk, la_Gb, p, la_err)
    enddo
    call cuda_check(cudaGetLastError(), 'la_blk_factor: launch')
  end subroutine la_blk_factor

  subroutine la_trsv(A, lda, m, x, upper)
  !x = T^-1 x, T the unit lower (upper=0: la_L) or unit upper (upper=1: la_M) factor triangle
    integer, intent(in) :: lda, m, upper
    real(wp), device :: A(lda,*), x(*)
    integer :: nt
    call la_inv_update(m)
    nt = (m+LA_NB-1)/LA_NB
    la_epoch = la_epoch + 1
    if (upper == 0) then
      call btrsv_kernel<<<nt, 256>>>(A, lda, m, x, la_Inv, 0, la_flags, la_cnt, la_epoch)
    else
      call btrsv_kernel<<<nt, 256>>>(A, lda, m, x, la_InvT, 1, la_flags, la_cnt, la_epoch)
    endif
  end subroutine la_trsv

  subroutine la_verify_leading(c, M, ld, invD, B)
  !ECG_GPU_LA_CHECK: the leading c x c blocks of the mirror must equal the host
  !arrays bit for bit (that is the invariant the partial upload relies on).
    integer,  intent(in) :: c, ld
    real(wp), intent(in) :: M(ld,*), invD(*), B(ld,*)
    real(wp), allocatable :: h(:,:), hv(:)
    integer :: nbad, ierr, j
    allocate(h(ld,c), hv(c))
    call cuda_check(cudaMemcpy(h, la_M, ld*c), 'la_verify: D2H M')
    nbad = count(h(1:c,1:c) /= M(1:c,1:c))
    call cuda_check(cudaMemcpy(h, la_L, ld*c), 'la_verify: D2H L')
    do j = 1, c-1                                  !L(i,j) = U(j,i), i > j
      nbad = nbad + count(h(j+1:c,j) /= M(j,j+1:c))
    enddo
    call cuda_check(cudaMemcpy(h, la_B, ld*c), 'la_verify: D2H B')
    nbad = nbad + count(h(1:c,1:c) /= B(1:c,1:c))
    call cuda_check(cudaMemcpy(hv, la_invD, c), 'la_verify: D2H invD')
    nbad = nbad + count(hv(1:c) /= invD(1:c))
    deallocate(h, hv)
    if (nbad /= 0) then
      write(*,'(1x,a,i0,a,i0)') 'FATAL ECG_GPU_LA_CHECK: device mirror differs from host in ', &
        nbad,' entries of the leading block of order ',c
      flush(6); call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
    endif
  end subroutine la_verify_leading

  subroutine gpu_gsepiis(k,n,M,nM,invD,B,nB,apprlambda,v,w,Tol, &
                         lambda,x,RelAcc,MaxIter,SpecifNorm,NumIter,ErrorCode)
  !Drop-in for GSEPIIS (linalg.f90): same arguments, same algorithm, same
  !outputs, including what GSEPIIS leaves in M (factor columns k..n), invD,
  !v, w and x. The O(n^2) work runs on the GPU mirror; only the trailing part
  !of M and B goes up and only columns k..n of M come back.
  !  LDLTF   rows k..n: dcopy (row -> column), dtrsv(L=U'), ldl_finish_kernel
  !  MTMVL   dsymv on the lower triangle of B
  !  LDLTS   dtrsv(U'), x*invD, dtrsv(U)
  !  VMMTMV  dsymv + ddot (lower triangles of B and M)
  !LDLTF of >= LA_NB rows runs blocked (la_blk_factor),
  !and the dtrsv/dsymv sweeps and the vector tail run in this module's kernels.
    integer  :: k,n,nM,nB,MaxIter,SpecifNorm,NumIter,ErrorCode
    real(wp) :: M(nM,*),invD(*),B(nB,*),v(*),w(*),x(*)
    real(wp) :: apprlambda,Tol,lambda,RelAcc
    integer  :: d, i, im, imax, herr(1), ierr, ncols, k1   !not "nb": that IS the dummy nB
    real(wp) :: NormOfDiff,NormOfDiffPrev,t1,t2,tc,a,b2,xx,hv(1),tlast,hsc(2)
    logical  :: notconverged, fast
    integer  :: itmax

    if (nB /= nM) then
      write(*,'(1x,a)') 'FATAL gpu_gsepiis: H and S must share the leading dimension'
      flush(6); call MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
    endif
    k1 = max(k,1)
    if (la_check) then
      !surface any earlier asynchronous error here rather than in a later copy
      call cuda_check(cudaDeviceSynchronize(), 'gpu_gsepiis: entry sync')
      call cuda_check(cudaGetLastError(), 'gpu_gsepiis: entry last error')
    endif
    call la_prepare(nM)
    d = min(k1, la_valid+1)
    la_ivalid = min(la_ivalid, d-1)   !factor rows >= d change in this call
    if (la_check .and. (d > 1)) call la_verify_leading(d-1, M, nM, invD, B)

    !Upload everything with max(row,col) >= d: columns d..n (contiguous) and
    !rows d..n of the leading columns (strided). invD(d..k-1): factor rows the
    !host holds but the device may not.
    if (d <= n) then
      call cuda_check(cudaMemcpy(la_M(1,d), M(1,d), nM*(n-d+1)), 'gpu_gsepiis: H2D M columns')
      call cuda_check(cudaMemcpy(la_B(1,d), B(1,d), nM*(n-d+1)), 'gpu_gsepiis: H2D B columns')
      call la_upload_rows(M, la_M, nM, d, n)
      call la_upload_rows(B, la_B, nM, d, n)
    endif
    if (k1 > d) then
      call cuda_check(cudaMemcpy(la_invD(d), invD(d), min(k1,n+1)-d), 'gpu_gsepiis: H2D invD')
      !factor columns d..k1-1 came from the host: L(d:k1-1, 1:k1-1) = U(1:k1-1, d:k1-1)'
      !(this also fills L's unused upper part of those rows, harmlessly)
      call blas_check(cublasDgeam(la_hdl, CUBLAS_OP_T, CUBLAS_OP_N, k1-d, k1-1, 1.0_wp, la_M(1,d), nM, &
                                  0.0_wp, la_L(d,1), nM, la_L(d,1), nM), 'gpu_gsepiis: geam L')
    endif
    call cuda_check(cudaMemcpy(la_v, v, n), 'gpu_gsepiis: H2D v')

    ErrorCode=0
    RelAcc=huge(RelAcc)
    NormOfDiffPrev=huge(NormOfDiffPrev)
    NormOfDiff=huge(NormOfDiff)
    NumIter=0

    !LDLTF(k,n): rows k..n of the factor. One row at a time, as the host's
    !unblocked path (the one the m=n single-row update always takes), or, for
    !LA_NB or more rows (the cold k=1 factorization of a step), by blocks of
    !LA_NB rows (la_blk_factor: same factor, BLAS-3 rounding order)
    herr(1)=0
    call cuda_check(cudaMemcpy(la_err, herr, 1), 'gpu_gsepiis: H2D err')
    if ((n-k1+1 >= LA_NB)) then
      call la_blk_factor(k1, n, nM)
    else
      do i = k1, n
        im = i-1
        if (im > 0) then
          call blas_check(cublasDcopy_v2(la_hdl, im, la_M(i,1), nM, la_M(1,i), 1), 'LDLTF dcopy')
          if ((i == k1) .and. (im >= LA_NB)) then
            call la_trsv(la_L, nM, im, la_M(1,i), 0)   !rows < k1: inverses current
          else
            call blas_check(cublasDtrsv_v2(la_hdl, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_N, CUBLAS_DIAG_UNIT, &
                                           im, la_L, nM, la_M(1,i), 1), 'LDLTF dtrsv')
          endif
        endif
        call ldl_finish_kernel<<<1, LA_RED>>>(la_M, la_L, nM, la_invD, i, la_err)
      enddo
    endif
    call cuda_check(cudaGetLastError(), 'gpu_gsepiis: ldl_finish launch')
    call cuda_check(cudaMemcpy(herr, la_err, 1), 'gpu_gsepiis: D2H err')
    if (herr(1) /= 0) then
      !Zero pivot at row herr(1): the host returns at once with columns k..i
      !written and invD(k..i-1) set. Reproduce exactly that, resync next time.
      i = herr(1)
      call cuda_check(cudaMemcpy(M(1,k1), la_M(1,k1), nM*(i-k1+1)), 'gpu_gsepiis: D2H M (error)')
      if (i > k1) call cuda_check(cudaMemcpy(invD(k1), la_invD(k1), i-k1), 'gpu_gsepiis: D2H invD (error)')
      ErrorCode=1
      la_valid=0
      return
    endif

    !inverse iteration
    fast = (n >= LA_NB)
    itmax = MaxIter
    notconverged=.true.
    do while ((notconverged).and.(NumIter<itmax))
      if (NumIter/=0) call blas_check(cublasDcopy_v2(la_hdl, n, la_x, 1, la_v, 1), 'II copy x->v')
      if (fast) then
        call la_symv(la_B, nM, n, la_v, la_w)
      else
        call blas_check(cublasDsymv_v2(la_hdl, CUBLAS_FILL_MODE_LOWER, n, 1.0_wp, la_B, nM, &
                                       la_v, 1, 0.0_wp, la_w, 1), 'II dsymv B')
      endif
      call blas_check(cublasDcopy_v2(la_hdl, n, la_w, 1, la_x, 1), 'II copy w->x')
      if (fast) then
        call la_trsv(la_L, nM, n, la_x, 0)
        call vmul_kernel<<<(n+255)/256, 256>>>(n, la_x, la_invD)
        call la_trsv(la_M, nM, n, la_x, 1)
        !vector tail on the device: t1=|x(imax)|, x=x/t1, NormOfDiff; one copy back
        call ii_post_kernel<<<1, LA_PB>>>(n, la_x, la_v, la_t, la_sc)
        call cuda_check(cudaMemcpy(hsc, la_sc, 2), 'gpu_gsepiis: D2H tail scalars')
        t1 = hsc(1)
        tlast = t1
        NormOfDiff = hsc(2)
      else
        call blas_check(cublasDtrsv_v2(la_hdl, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_N, CUBLAS_DIAG_UNIT, &
                                       n, la_L, nM, la_x, 1), 'II dtrsv L')
        call vmul_kernel<<<(n+255)/256, 256>>>(n, la_x, la_invD)
        call blas_check(cublasDtrsv_v2(la_hdl, CUBLAS_FILL_MODE_UPPER, CUBLAS_OP_N, CUBLAS_DIAG_UNIT, &
                                       n, la_M, nM, la_x, 1), 'II dtrsv U')
        call blas_check(cublasIdamax_v2(la_hdl, n, la_x, 1, imax), 'II idamax')
        call cuda_check(cudaMemcpy(hv, la_x(imax), 1), 'gpu_gsepiis: D2H max element')
        t1 = abs(hv(1))
        tlast = t1
        call blas_check(cublasDscal_v2(la_hdl, n, 1.0_wp/t1, la_x, 1), 'II dscal')
        call blas_check(cublasDdot_v2(la_hdl, n, la_x, 1, la_v, 1, a),  'II dot x.v')
        call blas_check(cublasDdot_v2(la_hdl, n, la_v, 1, la_v, 1, b2), 'II dot v.v')
        tc = a/b2
        call blas_check(cublasDcopy_v2(la_hdl, n, la_x, 1, la_t, 1), 'II copy x->t')
        call blas_check(cublasDaxpy_v2(la_hdl, n, -tc, la_v, 1, la_t, 1), 'II axpy')
        call blas_check(cublasDnrm2_v2(la_hdl, n, la_t, 1, t2), 'II nrm2')
        call blas_check(cublasDdot_v2(la_hdl, n, la_x, 1, la_x, 1, xx), 'II dot x.x')
        NormOfDiff = t2/sqrt(xx)
      endif
      if (Tol>0.0_wp) then
        if (NormOfDiff<=Tol) notconverged=.false.
      else
        if ((NormOfDiff>NormOfDiffPrev).and.(NormOfDiff<=abs(Tol))) notconverged=.false.
        NormOfDiffPrev=NormOfDiff
      endif
      NumIter=NumIter+1
      if (notconverged .and. fast .and. (NumIter==MaxIter)) then
        !The blocked solves multiply by explicit inverses of the 64x64 diagonal blocks.
        !On an ill-conditioned basis that can leave NormOfDiff just above a tight Tol
        !(seen: 1.3E-12 vs Tol=1E-12) where substitution (the host, cuBLAS) gets below
        !it. Continue from x with the substitution sequence, up to MaxIter more.
        if (la_check) write(*,'(1x,a,es9.2,a)') 'GPU-LA: blocked solve stalled at NormOfDiff=', &
                                                NormOfDiff,'; continuing with substitution'
        fast = .false.
        itmax = 2*MaxIter
        NormOfDiffPrev = huge(NormOfDiffPrev)
      endif
    enddo
    RelAcc=NormOfDiff
    if (notconverged) ErrorCode=2
    !Rayleigh quotient: t1=x'Bx, t2=x'(H-lambda S)x. The last iteration solved
    !M*x = w/tlast (w = B*v), so x'Mx = x'w/tlast without another sweep over
    !M. Both forms carry rounding of order eps*|M|*|x|^2 in t2.
    if ((n >= LA_NB)) then
      call la_symv(la_B, nM, n, la_x, la_t)
    else
      call blas_check(cublasDsymv_v2(la_hdl, CUBLAS_FILL_MODE_LOWER, n, 1.0_wp, la_B, nM, &
                                     la_x, 1, 0.0_wp, la_t, 1), 'RQ dsymv B')
    endif
    call blas_check(cublasDdot_v2(la_hdl, n, la_x, 1, la_t, 1, t1), 'RQ dot B')
    if (NumIter > 0) then
      call blas_check(cublasDdot_v2(la_hdl, n, la_x, 1, la_w, 1, t2), 'RQ dot x.w')
      t2 = t2/tlast
    else
      call blas_check(cublasDsymv_v2(la_hdl, CUBLAS_FILL_MODE_LOWER, n, 1.0_wp, la_M, nM, &
                                     la_x, 1, 0.0_wp, la_t, 1), 'RQ dsymv M')
      call blas_check(cublasDdot_v2(la_hdl, n, la_x, 1, la_t, 1, t2), 'RQ dot M')
    endif
    lambda=(t2/t1)+apprlambda
    select case (SpecifNorm)
    case (0) !x'Bx=1
      call blas_check(cublasDscal_v2(la_hdl, n, 1.0_wp/sqrt(t1), la_x, 1), 'norm B')
    case (1) !x'x=1
      call blas_check(cublasDdot_v2(la_hdl, n, la_x, 1, la_x, 1, xx), 'norm dot')
      call blas_check(cublasDscal_v2(la_hdl, n, 1.0_wp/sqrt(xx), la_x, 1), 'norm 2')
    end select

    !Back to the host: exactly what GSEPIIS itself would have changed.
    ncols = n-k1+1
    if (ncols > 0) then
      call cuda_check(cudaMemcpy(M(1,k1), la_M(1,k1), nM*ncols), 'gpu_gsepiis: D2H M columns')
      call cuda_check(cudaMemcpy(invD(k1), la_invD(k1), ncols),   'gpu_gsepiis: D2H invD')
    endif
    call cuda_check(cudaMemcpy(x, la_x, n), 'gpu_gsepiis: D2H x')
    call cuda_check(cudaMemcpy(v, la_v, n), 'gpu_gsepiis: D2H v')
    call cuda_check(cudaMemcpy(w, la_w, n), 'gpu_gsepiis: D2H w')
    la_valid = n
  end subroutine gpu_gsepiis

end module gpu_backend
