program test_fortran
  use molsymm
  use, intrinsic :: iso_c_binding
  implicit none

  integer(c_int) :: z(3), status, sigma, order, nd, ios, nfail
  integer(c_int) :: expect_order, expect_sigma, got_order, got_sigma
  real(c_double) :: xyz(3,3), primary, max_rmsd, got_rmsd
  type(c_ptr) :: handle, dhandle
  character(len=32) :: name
  character(len=512) :: data_dir, manifest, xyz_path, rel
  character(len=256) :: pg, source
  character(len=512) :: line
  type(ms_zatom) :: zatoms(3)
  real(c_double) :: ang
  integer :: u, nat
  integer(c_int), allocatable :: z_all(:)
  real(c_double), allocatable :: xyz_all(:,:)

  nfail = 0

  ! --- water smoke ---
  z = [8_c_int, 1_c_int, 1_c_int]
  xyz(:,1) = [0.0d0, 0.0d0, 0.1173d0]
  xyz(:,2) = [0.0d0, 0.7572d0, -0.4692d0]
  xyz(:,3) = [0.0d0, -0.7572d0, -0.4692d0]

  call ms_analyze(z, xyz, handle, status)
  if (status /= 0) then
    print *, "analyze failed: ", ms_last_error()
    stop 1
  end if
  call ms_point_group_name(handle, name, status)
  call ms_symmetry_number(handle, sigma, status)
  call ms_order(handle, order, status)
  print *, "point group ", trim(name), " sigma ", sigma, " order ", order
  if (trim(name) /= "C2v" .or. sigma /= 2 .or. order /= 4) then
    nfail = nfail + 1
  end if

  block
    character(len=2) :: short_name
    real(c_double) :: sym_xyz(3,3), sym_rmsd, f_in(3,3), f_out(3,3), h_in(9,9), h_out(9,9)
    integer :: k
    call ms_point_group_name(handle, short_name, status)
    if (status == 0) then
      print *, "expected short string buffer to return error"
      nfail = nfail + 1
    end if
    call ms_symmetrize(handle, sym_xyz, sym_rmsd, status)
    if (status /= 0 .or. sym_rmsd > 1.0d-6) then
      print *, "ms_symmetrize failed"
      nfail = nfail + 1
    end if
    f_in = 0.0d0
    f_in(1, 2) = 0.05d0
    h_in = 0.0d0
    do k = 1, 9
      h_in(k, k) = 1.0d0
    end do
    call ms_symmetrize_data(z, xyz, "C2v", sym_xyz, sym_rmsd, status, &
                            forces=f_in, hessian=h_in, forces_out=f_out, hessian_out=h_out)
    if (status /= 0 .or. abs(f_out(1, 2) + f_out(1, 3)) > 1.0d-10) then
      print *, "ms_symmetrize_data failed"
      nfail = nfail + 1
    end if
    call ms_symmetrize_data(z, xyz, "C2v", sym_xyz, sym_rmsd, status, forces_out=f_out)
    if (status == 0) then
      print *, "expected forces_out without forces to fail"
      nfail = nfail + 1
    end if
  end block

  call ms_unique_displacements(handle, 1.0d-3, dhandle, status)
  call ms_n_displacements(dhandle, nd, status)
  print *, "n displacements ", nd
  if (nd /= 6) nfail = nfail + 1

  block
    integer(c_int) :: idisp
    real(c_double) :: disp_p(3,3), disp_m(3,3), disp_short(3,2)
    real(c_double) :: gp_zero(54), gm_zero(54), hess_rec(81)
    call ms_displacement_geometry(dhandle, 1_c_int, 1_c_int, disp_short, status)
    if (status == 0) nfail = nfail + 1
    call ms_displacement_geometry(dhandle, 0_c_int, 1_c_int, disp_p, status)
    if (status == 0) nfail = nfail + 1
    call ms_displacement_geometry(dhandle, nd + 1_c_int, 1_c_int, disp_p, status)
    if (status == 0) nfail = nfail + 1
    do idisp = 1_c_int, nd
      call ms_displacement_geometry(dhandle, idisp, 1_c_int, disp_p, status)
      if (status /= 0) nfail = nfail + 1
      call ms_displacement_geometry(dhandle, idisp, 0_c_int, disp_m, status)
      if (status /= 0) nfail = nfail + 1
    end do
    gp_zero = 0.0d0
    gm_zero = 0.0d0
    call ms_hessian_from_gradients(dhandle, gp_zero(1:10), gm_zero, hess_rec, status)
    if (status == 0) then
      print *, "expected short g_plus to fail"
      nfail = nfail + 1
    end if
    call ms_hessian_from_gradients(dhandle, gp_zero, gm_zero, hess_rec(1:10), status)
    if (status == 0) then
      print *, "expected short hess_out to fail"
      nfail = nfail + 1
    end if
    call ms_hessian_from_gradients(dhandle, gp_zero, gm_zero, hess_rec, status)
    if (status /= 0 .or. maxval(abs(hess_rec)) > 1.0d-10) then
      print *, "ms_hessian_from_gradients failed"
      nfail = nfail + 1
    end if
  end block

  call ms_release_displacements(dhandle)

  block
    type(c_ptr) :: fhandle, ahandle
    integer(c_int) :: nrep, npieces, atom0, ncopies, copy_atoms(2), piece_atoms(2)
    integer(c_signed_char) :: fmask(3)
    real(c_double) :: rep_xyz(3,2), xyz_out(3,3), xyz_short(3,2)
    call ms_fragmentation(handle, fhandle, status)
    if (status /= 0) then
      print *, "fragmentation failed: ", ms_last_error()
      nfail = nfail + 1
    else
      call ms_n_representatives(fhandle, nrep, status)
      if (nrep /= 2) nfail = nfail + 1
      call ms_representative_atom(fhandle, 1_c_int, atom0, status)
      if (status /= 0 .or. atom0 /= 1_c_int) then
        print *, "representative atom 1-based index expected 1, got ", atom0
        nfail = nfail + 1
      end if
      call ms_n_copies(fhandle, ncopies, status)
      if (status /= 0 .or. ncopies < 1_c_int) nfail = nfail + 1
      block
        integer(c_int) :: ncopy_at
        call ms_copy_n_atoms(fhandle, 1_c_int, ncopy_at, status)
        if (status /= 0 .or. ncopy_at < 1_c_int) nfail = nfail + 1
      end block
      copy_atoms = 0_c_int
      call ms_copy_atoms(fhandle, 1_c_int, copy_atoms, status)
      if (status /= 0 .or. copy_atoms(1) < 1_c_int .or. copy_atoms(1) > 3_c_int) then
        nfail = nfail + 1
      end if
      call ms_fragment_mask(fhandle, fmask, status)
      if (status /= 0 .or. sum(int(fmask)) /= int(nrep)) nfail = nfail + 1
      rep_xyz = xyz(:, 1:2)
      call ms_reconstruct(fhandle, rep_xyz, xyz_out, status)
      if (status /= 0 .or. maxval(abs(xyz_out - xyz)) > 1.0d-6) nfail = nfail + 1
      call ms_release_fragmentation(fhandle)
    end if
    call ms_subgroup_assembly(handle, "C2v", ahandle, status)
    if (status /= 0) then
      print *, "subgroup_assembly failed: ", ms_last_error()
      nfail = nfail + 1
    else
      call ms_assembly_n_pieces(ahandle, npieces, status)
      if (npieces /= 1) nfail = nfail + 1
      block
        integer(c_int) :: npiece_at
        call ms_assembly_piece_n_atoms(ahandle, 1_c_int, npiece_at, status)
        if (status /= 0 .or. npiece_at /= 2_c_int) nfail = nfail + 1
      end block
      piece_atoms = 0_c_int
      call ms_assembly_piece_atoms(ahandle, 1_c_int, piece_atoms, status)
      if (status /= 0 .or. piece_atoms(1) /= 1_c_int) nfail = nfail + 1
      call ms_assemble(ahandle, xyz(:, 1:2), xyz_short, status)
      if (status == 0) nfail = nfail + 1
      call ms_assemble(ahandle, xyz(:, 1:2), xyz_out, status)
      if (status /= 0 .or. maxval(abs(xyz_out - xyz)) > 1.0d-6) nfail = nfail + 1
      call ms_release_assembly(ahandle)
    end if
  end block

  call ms_release(handle)

  ! --- wyckoff smoke ---
  block
    type(c_ptr) :: thandle, phandle, whandle
    integer(c_int) :: nsites, nplans, norb, mult, dof, z_au(2)
    character(len=16) :: label
    character(len=8) :: site_labels(2)
    real(c_double) :: au_xyz(3,2)
    call ms_wyckoff_positions("Oh", thandle, status)
    if (status /= 0) then
      print *, "wyckoff_positions failed: ", ms_last_error()
      nfail = nfail + 1
    else
      call ms_wyckoff_n_sites(thandle, nsites, status)
      if (nsites < 5) nfail = nfail + 1
      call ms_wyckoff_site_label(thandle, 1_c_int, label, status)
      call ms_wyckoff_site_multiplicity(thandle, 1_c_int, mult, status)
      call ms_wyckoff_site_dof(thandle, 1_c_int, dof, status)
      if (mult /= 1_c_int .or. dof /= 0_c_int) nfail = nfail + 1
      call ms_release_wyckoff_table(thandle)
    end if
    call ms_wyckoff_plans_nsites("Oh", 12_c_int, phandle, status)
    if (status /= 0) then
      print *, "wyckoff_plans failed: ", ms_last_error()
      nfail = nfail + 1
    else
      call ms_wyckoff_n_plans(phandle, nplans, status)
      if (nplans < 2) nfail = nfail + 1
      call ms_wyckoff_plan_n_orbits(phandle, 1_c_int, norb, status)
      call ms_wyckoff_plan_orbit_label(phandle, 1_c_int, 1_c_int, label, status)
      call ms_release_wyckoff_plans(phandle)
    end if
    z_au = [16_c_int, 9_c_int]
    au_xyz(:,1) = [0.0d0, 0.0d0, 0.0d0]
    au_xyz(:,2) = [0.0d0, 0.0d0, 1.56d0]
    site_labels = ["1a", "6a"]
    call ms_assemble_from_au("Oh", z_au, au_xyz, site_labels, whandle, status)
    if (status /= 0) then
      print *, "assemble_from_au failed: ", ms_last_error()
      nfail = nfail + 1
    else
      call ms_point_group_name(whandle, name, status)
      call ms_order(whandle, order, status)
      if (trim(name) /= "Oh" .or. order /= 48_c_int) nfail = nfail + 1
      call ms_release(whandle)
    end if
  end block

  ! --- z-matrix smoke ---
  ang = 104.5d0 * acos(-1.0d0) / 180.0d0
  zatoms = ms_zatom(0, 0, 0, 0, 0.0d0, 0.0d0, 0.0d0)
  zatoms(1)%atomic_number = 8
  zatoms(2)%atomic_number = 1
  zatoms(2)%bond_to = 1
  zatoms(2)%distance = 0.957d0
  zatoms(3)%atomic_number = 1
  zatoms(3)%bond_to = 1
  zatoms(3)%angle_to = 2
  zatoms(3)%distance = 0.957d0
  zatoms(3)%angle = ang
  call ms_analyze_zmatrix(zatoms, handle, status)
  if (status /= 0) then
    print *, "z-matrix analyze failed: ", ms_last_error()
    stop 1
  end if
  call ms_point_group_name(handle, name, status)
  print *, "z-matrix point group ", trim(name)
  if (trim(name) /= "C2v") nfail = nfail + 1
  call ms_release(handle)

  block
    real(c_double) :: zmat_xyz(3,3)
    call ms_zmatrix_to_xyz(zatoms, zmat_xyz, status)
    if (status /= 0) then
      print *, "ms_zmatrix_to_xyz failed"
      nfail = nfail + 1
    else if (abs(norm2(zmat_xyz(:,2) - zmat_xyz(:,1)) - 0.957d0) > 1.0d-6) then
      print *, "ms_zmatrix_to_xyz bond length mismatch"
      nfail = nfail + 1
    end if
  end block

  block
    integer(c_int) :: tet_z(4)
    real(c_double) :: tet_xyz(3,4), csm_xyz(3,4), csm_val, csm_rms
    tet_z = [1_c_int, 1_c_int, 1_c_int, 1_c_int]
    tet_xyz(:,1) = [1.0d0, 1.0d0, 1.0d0]
    tet_xyz(:,2) = [1.0d0, -1.0d0, -1.0d0]
    tet_xyz(:,3) = [-1.0d0, 1.0d0, -1.0d0]
    tet_xyz(:,4) = [-1.0d0, -1.0d0, 1.0d0]
    call ms_csm(tet_z, tet_xyz, "D4h", csm_val, status, rmsd=csm_rms, xyz_out=csm_xyz)
    if (status /= 0 .or. abs(csm_val - 100.0d0 / 3.0d0) > 1.0d-4 .or. csm_rms <= 0.0d0) then
      print *, "ms_csm D4h failed", status, csm_val
      nfail = nfail + 1
    end if
  end block

  ! --- smoke manifest ---
  call get_environment_variable("MOLSYMM_TEST_DATA_DIR", data_dir, status=ios)
  if (len_trim(data_dir) == 0) then
    data_dir = "tests/data"
  end if
  manifest = trim(data_dir)//"/manifest_smoke.tsv"
  open(newunit=u, file=trim(manifest), status="old", action="read", iostat=ios)
  if (ios /= 0) then
    print *, "cannot open manifest ", trim(manifest)
    stop 1
  end if
  read(u, "(A)", iostat=ios) line  ! header
  do
    read(u, "(A)", iostat=ios) line
    if (ios /= 0) exit
    if (len_trim(line) == 0) cycle
    call parse_manifest_line(line, rel, pg, expect_order, expect_sigma, primary, max_rmsd, source)
    xyz_path = trim(data_dir)//"/"//trim(rel)
    call load_xyz_file(xyz_path, z_all, xyz_all, nat, ios)
    if (ios /= 0) then
      print *, "FAIL load ", trim(xyz_path)
      nfail = nfail + 1
      cycle
    end if
    call ms_analyze(z_all, xyz_all, handle, status, primary=primary)
    if (status /= 0) then
      print *, "FAIL analyze ", trim(rel), " ", ms_last_error()
      nfail = nfail + 1
      if (allocated(z_all)) deallocate(z_all)
      if (allocated(xyz_all)) deallocate(xyz_all)
      cycle
    end if
    call ms_point_group_name(handle, name, status)
    call ms_symmetry_number(handle, got_sigma, status)
    call ms_order(handle, got_order, status)
    call ms_rmsd(handle, got_rmsd, status)
    if (trim(name) /= trim(pg) .or. got_order /= expect_order .or. got_sigma /= expect_sigma) then
      print *, "FAIL ", trim(rel), " expect ", trim(pg), expect_order, expect_sigma, &
               " got ", trim(name), got_order, got_sigma
      nfail = nfail + 1
    else if (got_rmsd >= max_rmsd) then
      print *, "FAIL ", trim(rel), " rmsd ", got_rmsd, " max ", max_rmsd
      nfail = nfail + 1
    end if
    call ms_release(handle)
    if (allocated(z_all)) deallocate(z_all)
    if (allocated(xyz_all)) deallocate(xyz_all)
  end do
  close(u)

  if (nfail /= 0) then
    print *, nfail, " fortran failures"
    stop 1
  end if
  print *, "fortran smoke ok"
contains

  subroutine parse_manifest_line(line, rel, pg, order, sigma, primary, max_rmsd, source)
    character(len=*), intent(in) :: line
    character(len=*), intent(out) :: rel, pg, source
    integer(c_int), intent(out) :: order, sigma
    real(c_double), intent(out) :: primary, max_rmsd
    integer :: p1, p2, p3, p4, p5, p6
    character(len=64) :: tok
    p1 = index(line, char(9))
    rel = line(1:p1-1)
    p2 = p1 + index(line(p1+1:), char(9))
    pg = adjustl(line(p1+1:p2-1))
    p3 = p2 + index(line(p2+1:), char(9))
    tok = adjustl(line(p2+1:p3-1)); read(tok, *) order
    p4 = p3 + index(line(p3+1:), char(9))
    tok = adjustl(line(p3+1:p4-1)); read(tok, *) sigma
    p5 = p4 + index(line(p4+1:), char(9))
    tok = adjustl(line(p4+1:p5-1)); read(tok, *) primary
    p6 = p5 + index(line(p5+1:), char(9))
    tok = adjustl(line(p5+1:p6-1)); read(tok, *) max_rmsd
    source = adjustl(line(p6+1:))
  end subroutine

  subroutine load_xyz_file(path, z_all, xyz_all, nat, ios)
    character(len=*), intent(in) :: path
    integer(c_int), allocatable, intent(out) :: z_all(:)
    real(c_double), allocatable, intent(out) :: xyz_all(:,:)
    integer, intent(out) :: nat, ios
    integer :: uu, k
    character(len=256) :: buf
    character(len=8) :: sym
    real(c_double) :: xx, yy, zz
    open(newunit=uu, file=trim(path), status="old", action="read", iostat=ios)
    if (ios /= 0) return
    read(uu, *, iostat=ios) nat
    if (ios /= 0) then; close(uu); return; end if
    read(uu, "(A)", iostat=ios) buf
    allocate(z_all(nat), xyz_all(3, nat))
    do k = 1, nat
      read(uu, *, iostat=ios) sym, xx, yy, zz
      if (ios /= 0) then; close(uu); return; end if
      z_all(k) = int(atomic_number(trim(sym)), c_int)
      xyz_all(:, k) = [xx, yy, zz]
    end do
    close(uu)
  end subroutine

  integer function atomic_number(s)
    character(len=*), intent(in) :: s
    select case (s)
    case ("H"); atomic_number = 1
    case ("He"); atomic_number = 2
    case ("Li"); atomic_number = 3
    case ("Be"); atomic_number = 4
    case ("B"); atomic_number = 5
    case ("C"); atomic_number = 6
    case ("N"); atomic_number = 7
    case ("O"); atomic_number = 8
    case ("F"); atomic_number = 9
    case ("Ne"); atomic_number = 10
    case ("Na"); atomic_number = 11
    case ("Mg"); atomic_number = 12
    case ("Al"); atomic_number = 13
    case ("Si"); atomic_number = 14
    case ("P"); atomic_number = 15
    case ("S"); atomic_number = 16
    case ("Cl"); atomic_number = 17
    case ("Ar"); atomic_number = 18
    case ("K"); atomic_number = 19
    case ("Ca"); atomic_number = 20
    case ("Sc"); atomic_number = 21
    case ("Ti"); atomic_number = 22
    case ("V"); atomic_number = 23
    case ("Cr"); atomic_number = 24
    case ("Mn"); atomic_number = 25
    case ("Fe"); atomic_number = 26
    case ("Co"); atomic_number = 27
    case ("Ni"); atomic_number = 28
    case ("Cu"); atomic_number = 29
    case ("Zn"); atomic_number = 30
    case ("Ga"); atomic_number = 31
    case ("Ge"); atomic_number = 32
    case ("As"); atomic_number = 33
    case ("Se"); atomic_number = 34
    case ("Br"); atomic_number = 35
    case ("Kr"); atomic_number = 36
    case ("Rb"); atomic_number = 37
    case ("Sr"); atomic_number = 38
    case ("Y"); atomic_number = 39
    case ("Zr"); atomic_number = 40
    case ("Nb"); atomic_number = 41
    case ("Mo"); atomic_number = 42
    case ("Tc"); atomic_number = 43
    case ("Ru"); atomic_number = 44
    case ("Rh"); atomic_number = 45
    case ("Pd"); atomic_number = 46
    case ("Ag"); atomic_number = 47
    case ("Cd"); atomic_number = 48
    case ("In"); atomic_number = 49
    case ("Sn"); atomic_number = 50
    case ("Sb"); atomic_number = 51
    case ("Te"); atomic_number = 52
    case ("I"); atomic_number = 53
    case ("Xe"); atomic_number = 54
    case ("Cs"); atomic_number = 55
    case ("Ba"); atomic_number = 56
    case ("La"); atomic_number = 57
    case ("Hf"); atomic_number = 72
    case ("Ta"); atomic_number = 73
    case ("W"); atomic_number = 74
    case ("Re"); atomic_number = 75
    case ("Os"); atomic_number = 76
    case ("Ir"); atomic_number = 77
    case ("Pt"); atomic_number = 78
    case ("Au"); atomic_number = 79
    case ("Hg"); atomic_number = 80
    case default
      print *, "unknown element ", s
      stop 1
    end select
  end function

end program test_fortran
