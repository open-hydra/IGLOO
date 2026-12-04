!> The constants of the materials: what they are, and where each value comes from.
!  A constant of a material comes from input.ini, in the section of its group ([IGLOO-Phase], [IGLOO-Evaporation],
!  [IGLOO-Combustion], [IGLOO-Solidification], [IGLOO-Breakup]), or from the material's line of
!  INPUT/<prefix>phase.txt, as key=value.
!    input.ini   one value per material; - leaves the material's value to the phase file; 0 is a value.
!    phase file  0 or absent is "not given" (none, off for carried, residue).
!  input.ini wins; a constant that both give is reported by a warning. ATLAS writes every constant on every line, so a
!  material takes only those of the models it runs (apply_constants), and only those are asked for (require).
module IGLOO_Material_Constants
  use, intrinsic :: iso_fortran_env, only: R8 => real64
  implicit none
  private
  public :: Register_Constants, resolve_constants, apply_constants, require, print_constants
  public :: constant_source, constant_value, constant_key, constant_section, material_label, next_word, count_words
  public :: removed_constant

  !> Where the value of a constant comes from
  integer, parameter, public :: FROM_NONE = 0, FROM_INI = 1, FROM_PHASE = 2

  !> The constants; those of the breakup models (their defaults: Lib_INI) follow C_RHOSOL, the two words come last
  integer, parameter, public :: C_EMISS = 1, C_LV = 2, C_KLIQ = 3, C_MULIQ = 4, C_SIGMA = 5,                       &
                                C_MV = 6, C_CPV = 7, C_TBOIL = 8, C_PBOIL = 9, C_LE = 10, C_ALPHAE = 11,           &
                                C_QCOMB = 12, C_TBURN = 13, C_KBURN = 14, C_NBURN = 15, C_BETA = 16,               &
                                C_TIGN = 17, C_DSTOP = 18, C_DBURN = 19, C_DGEN = 20,                              &
                                C_SHARE = 21, C_YIELD = 22, C_CARRY0 = 23, C_DRES = 24,                            &
                                C_TMELT = 25, C_HFUS = 26, C_CPSOL = 27, C_TNUC = 28, C_RHOSOL = 29
  integer, parameter :: NBRK = 20                                          ! the constants of the breakup models
  integer, parameter, public :: C_CARRIED = C_RHOSOL + NBRK + 1, C_RESIDUE = C_CARRIED + 1
  integer, parameter :: NREAL = C_RHOSOL + NBRK, NCONST = C_RESIDUE
  integer, parameter :: wlen = 128                                         ! a word of a line or of a value

  type :: constant_t
    character(len=20)             :: key   = ''
    character(len=16)             :: group = ''    ! the section of input.ini, without IGLOO-
    character(len=12)             :: rule  = ''    ! the values allowed
    character(len=:), allocatable :: desc
  end type constant_t

  type(constant_t), allocatable    :: table(:)
  integer,          allocatable    :: source(:,:)  ! (constant, material): FROM_NONE, FROM_INI or FROM_PHASE
  real(R8),         allocatable    :: values(:,:)  ! (constant, material): the value, where there is one
  character(len=wlen), allocatable :: words(:,:)   ! the same of the two words, C_CARRIED and C_RESIDUE
  character(len=20),   allocatable :: names(:)     ! the materials

  !> The other name of boiling-temperature in input.ini, the one ICE also reads
  character(len=*), parameter :: tboil_alias = 'Tboil'

contains

  !> The constants, with their section, the values allowed and their description.
  subroutine fill_table()
    integer :: n

    if (allocated(table)) return
    allocate(table(NCONST))

    call define(C_EMISS, 'Phase', 'emissivity', '>= 0', 'Surface emissivity of the grey-body exchange with the local '// &
                'gas temperature; not given or 0: no radiation; above 1 it is cut to 1 with a warning; it replaces an '// &
                'Emissivity column')
    call define(C_LV, 'Phase', 'latent-heat', '> 0', 'Latent heat of vaporisation [J/kg]; required by evaporation '// &
                'and by combustion = direct, unless properties.dat has an Lv column (refused beside it)')
    call define(C_KLIQ, 'Phase', 'k-liq', '> 0', 'Conductivity of the liquid [W/(m K)]; required by '// &
                'liquid-conduction = P2T unless properties.dat has a Conductivity column, which it replaces')
    call define(C_MULIQ, 'Phase', 'mu-liq', '> 0', 'Viscosity of the liquid [Pa s]; required by breakup and by '// &
                'liquid-conduction = P2T unless properties.dat has a Viscosity column, which it replaces')
    call define(C_SIGMA, 'Phase', 'sigma', '> 0', 'Surface tension of the liquid [N/m]; required by breakup unless '// &
                'properties.dat has a Sigma column, which it replaces')

    call define(C_MV, 'Evaporation', 'vapour-molar-mass', '> 0', 'Molar mass of the vapour [kg/kmol]; required by '// &
                'evaporation unless properties.dat has an Mv column (refused beside it)')
    call define(C_CPV, 'Evaporation', 'vapour-specific-heat', '>= 0', 'Specific heat of the vapour [J/(kg K)]; '// &
                'required by evaporation unless properties.dat has a Cpv column, which it replaces')
    call define(C_TBOIL, 'Evaporation', 'boiling-temperature', '> 0', 'Boiling temperature at boiling-pressure [K]; '// &
                'required by evaporation')
    call define(C_PBOIL, 'Evaporation', 'boiling-pressure', '> 0', 'Pressure at which boiling-temperature is given '// &
                '[Pa]: the Clausius-Clapeyron line passes through the two, and a Psat column must give this pressure '// &
                'there within a factor 2; not given: 101325')
    call define(C_LE, 'Evaporation', 'lewis-number', '> 0', 'Lewis number of the vapour in the gas; required by '// &
                'evaporation')
    call define(C_ALPHAE, 'Evaporation', 'alpha-e', '> 0', 'Evaporation (accommodation) coefficient; required by '// &
                'evaporation-interface = LK')

    call define(C_QCOMB, 'Combustion', 'q-comb', '>= 0', 'Heat of reaction per kg burnt [J/kg]; required by both models')
    call define(C_TBURN, 'Combustion', 'T-burn', '> 0', 'Burning temperature [K]; required by combustion = direct')
    call define(C_KBURN, 'Combustion', 'K-burn', '> 0', 'Burn-rate coefficient of the d^n law in pure oxidiser, X = 1 '// &
                '[m^n-burn/s]; required by combustion = Beckstead')
    call define(C_NBURN, 'Combustion', 'n-burn', 'in (0, 3)', 'Diameter exponent of the d^n law; required by '// &
                'combustion = Beckstead')
    call define(C_BETA, 'Combustion', 'beta-part', 'in [0, 1]', 'Share of q-comb kept by the drop; required by '// &
                'combustion = Beckstead')
    call define(C_TIGN, 'Combustion', 'T-ign', '> 0', 'Ignition temperature [K]; required by combustion = Beckstead')
    call define(C_DSTOP, 'Combustion', 'd-stop', '>= 0', 'Diameter of the inert residue, where the burning stops '// &
                '[m]; not given or 0: the drop burns out; not with d-burnout, nor with carry')
    call define(C_DBURN, 'Combustion', 'd-burnout', '>= 0', 'Diameter at which a burning drop without residue is '// &
                'handed whole to the gas [m]; not given or 0: the size built into the solver')
    call define(C_DGEN, 'Combustion', 'd-gen', '> 0', 'Diameter of the drops of the mass a burning material '// &
                'generates in another phase [m]; a coupler needs it, IGLOO only holds it')
    call define(C_SHARE, 'Combustion', 'share', 'in (0, 1]', 'Part of the carried material formed by the burning '// &
                'that stays on the drop; required by carry = constant (Gallier21 gives its own)')
    call define(C_YIELD, 'Combustion', 'yield', '> 0', 'Mass of the carried material formed per kg burnt; required '// &
                'by carry (ATLAS takes it from the carry reaction)')
    call define(C_CARRY0, 'Combustion', 'carried-0', 'in [0, 1)', 'Mass fraction of the carried material in the '// &
                'injected drop (carry); not given: 0')
    call define(C_DRES, 'Combustion', 'd-residue', '>= 0', 'Diameter of the residue parcels of residue = on [m]; '// &
                'not given or 0: one residue per drop')

    call define(C_TMELT, 'Solidification', 'T-melt', '> 0', 'Melting temperature [K]; required by solidification = on')
    call define(C_HFUS, 'Solidification', 'h-fus', '> 0', 'Heat of fusion [J/kg]; required by solidification = on')
    call define(C_CPSOL, 'Solidification', 'cp-solid', '> 0', 'Specific heat of the solid [J/(kg K)]; required by '// &
                'solidification = on')
    call define(C_TNUC, 'Solidification', 'T-nuc', '>= 0', 'Nucleation temperature of the supercooled liquid [K], '// &
                'below T-melt; not given or 0: 0.8 T-melt')
    call define(C_RHOSOL, 'Solidification', 'rho-solid', '>= 0', 'Density of the solid [kg/m^3]; not given or 0: '// &
                'that of the liquid')

    n = C_RHOSOL
    call breakup('Cd',       'Pilch-Erdman; not given: 1')
    call breakup('B',        'Pilch-Erdman; not given: 0.116')
    call breakup('WeBag',    'Reitz-Diawakar; not given: 6')
    call breakup('Cb',       'Reitz-Diawakar; not given: pi')
    call breakup('Cstrip',   'Reitz-Diawakar; not given: 0.5')
    call breakup('Cs',       'Reitz-Diawakar; not given: 20')
    call breakup('B0',       'Reitz-KHRT; not given: 0.61')
    call breakup('B1',       'Reitz-KHRT; not given: 20')
    call breakup('Ctau',     'Reitz-KHRT; not given: 1')
    call breakup('CRT',      'Reitz-KHRT; not given: 0.1')
    call breakup('mShedLim', 'Reitz-KHRT; not given: 0.03')
    call breakup('WeLimit',  'Reitz-KHRT; not given: 6')
    call breakup('Comega',   'TAB, ETAB; not given: 8')
    call breakup('Cmu',      'TAB, ETAB; not given: 5')
    call breakup('WeCrit',   'TAB, ETAB: the critical Weber number as written (stored doubled); not given: 6')
    call breakup('method',   'TAB: the product sizes, 1 (one size) or 2 (Rosin-Rammler); not given: 2')
    call breakup('n',        'TAB: the Rosin-Rammler exponent of method = 2; not given: 3.5')
    call breakup('k1',       'ETAB; not given: 0.2222')
    call breakup('k2',       'ETAB; not given: 0.2222')
    call breakup('WeTrans',  'ETAB; not given: 80')

    call define(C_CARRIED, 'Combustion', 'carried', '', 'The carried material: the name of a material of the phase '// &
                'file with 0 groups, or none; required by carry')
    call define(C_RESIDUE, 'Combustion', 'residue', 'on, off', 'on: at burnout the carried material becomes a '// &
                'parcel of its own (carry); not given or off: it goes to the gas')

  contains

    subroutine define(c, group, key, rule, desc)
      integer,          intent(in) :: c
      character(len=*), intent(in) :: group, key, rule, desc
      table(c)%key = key; table(c)%group = group; table(c)%rule = rule; table(c)%desc = desc
    end subroutine define

    subroutine breakup(key, desc)
      character(len=*), intent(in) :: key, desc
      n = n + 1
      call define(n, 'Breakup', key, '>= 0', desc)
    end subroutine breakup

  end subroutine fill_table


  !> The constants into the documentation registry, under the section of their group.
  subroutine Register_Constants()
    use IGLOO_Input_Registry, only: reg
    character(len=1), target, save :: dummy = '-'      ! a name alone: its value is never read
    character(len=*), parameter :: groups(5) = [character(len=14) :: 'Phase', 'Evaporation', 'Combustion', &
                                                'Solidification', 'Breakup']
    integer :: c, g

    call fill_table()
    do g = 1, size(groups)
      do c = 1, NCONST
        if (trim(table(c)%group) /= trim(groups(g))) cycle
        call reg%add(constant_section(c), constant_key(c), dummy, '-', table(c)%desc//'; one value per material', &
                     trim(table(c)%rule), .false.)
        if (c == C_TBOIL) call reg%add(constant_section(c), tboil_alias, dummy, '-', &
                                       'Alias of boiling-temperature; give one or the other', '> 0', .false.)
      enddo
    enddo
  end subroutine Register_Constants


  !> Every constant of every material: that of input.ini (ini), else that of its line of the phase file (lines: the
  !  text after the name and the groups).
  subroutine resolve_constants(ini, matNames, lines)
    use finer,         only: file_ini
    use IGLOO_Mod_MPI, only: mpi_is_root
    type(file_ini),   intent(inout) :: ini
    character(len=*), intent(in)    :: matNames(:), lines(:)
    real(R8)            :: x(size(matNames)), atlas(NREAL, size(matNames))
    character(len=wlen) :: w(size(matNames)), wAtlas(NREAL+1:NCONST, size(matNames))
    logical             :: given(size(matNames)), onLine
    character(len=:), allocatable :: key, a, b
    integer :: c, m, nmat

    call fill_table()
    nmat = size(matNames)
    if (allocated(source)) deallocate(source, values, words, names)
    allocate(source(NCONST, nmat), values(NREAL, nmat), words(NREAL+1:NCONST, nmat), names(nmat))
    source = FROM_NONE; values = 0._R8; words = ''; names = matNames

    call check_sections(ini)
    atlas = 0._R8; wAtlas = ''
    do m = 1, nmat
      call read_line(m, trim(lines(m)), atlas(:,m), wAtlas(:,m))
    enddo

    do c = 1, NCONST
      call read_ini(ini, c, x, w, given, key)
      do m = 1, nmat
        if (c <= NREAL) then
          onLine = atlas(c,m) /= 0._R8
        else
          onLine = len_trim(wAtlas(c,m)) > 0
        endif
        if (given(m)) then
          source(c,m) = FROM_INI
          if (c <= NREAL) then
            values(c,m) = x(m)
          else
            words(c,m) = w(m)
          endif
        elseif (onLine) then
          source(c,m) = FROM_PHASE
          if (c <= NREAL) then
            values(c,m) = atlas(c,m)
          else
            words(c,m) = wAtlas(c,m)
          endif
        endif
        if (given(m) .and. onLine .and. mpi_is_root) then
          if (c <= NREAL) then
            a = rtoa(x(m)); b = rtoa(atlas(c,m))
          else
            a = trim(w(m)); b = trim(wAtlas(c,m))
          endif
          write(*,'(A)') '[WARNING] IGLOO: material '//itoa(m)//' ('//trim(names(m))//'): '//key// &
            ' is given by input.ini, ['//constant_section(c)//'] '//a//', and by '//phase_file()//', '//b// &
            ': the value of input.ini is used'
        endif
      enddo
    enddo
  end subroutine resolve_constants


  !> A key of the five sections that is no constant of its section stops the run: an optional constant that is
  !  misspelt would take its default without a word.
  subroutine check_sections(ini)
    use finer, only: file_ini
    type(file_ini), intent(inout) :: ini
    character(len=:), allocatable :: pairs(:), section, done, key
    integer :: c, k

    done = ' '
    do c = 1, NCONST
      section = constant_section(c)
      if (index(done, ' '//section//' ') > 0) cycle
      done = done//section//' '
      do while (ini%loop(section_name=section, option_pairs=pairs))
        key = trim(adjustl(pairs(1)))
        if (section == constant_section(C_TBOIL) .and. key == tboil_alias) cycle
        do k = 1, NCONST
          if (constant_key(k) == key .and. constant_section(k) == section) exit
        enddo
        if (len(removed_constant(key)) > 0) call refuse('['//section//'] '//key//' '//removed_constant(key), &
                                                        'IGLOO: a removed constant')
        if (k > NCONST) call refuse('['//section//'] '//key//' is no constant of this section; its constants are '// &
                                    key_list(trim(table(c)%group)), 'IGLOO: unknown key in a section of constants')
      enddo
    enddo
  end subroutine check_sections


  !> The values input.ini gives for constant c (given: false for - and for an absent key) and the key it uses.
  subroutine read_ini(ini, c, x, w, given, key)
    use finer, only: file_ini
    type(file_ini),                intent(in)  :: ini
    integer,                       intent(in)  :: c
    real(R8),                      intent(out) :: x(:)
    character(len=*),              intent(out) :: w(:)
    logical,                       intent(out) :: given(:)
    character(len=:), allocatable, intent(out) :: key
    character(len=:), allocatable :: text, alias
    character(len=wlen) :: field
    integer :: m, p

    x = 0._R8; w = ''; given = .false.
    key  = constant_key(c)
    text = ini_text(ini, constant_section(c), key)
    if (c == C_TBOIL) then
      alias = ini_text(ini, constant_section(c), tboil_alias)
      if (len(alias) > 0) then
        if (len(text) > 0) call refuse('['//constant_section(c)//']: give '//key//' or its alias '//tboil_alias// &
          ', not both', 'IGLOO: give boiling-temperature or its alias Tboil, not both')
        key = tboil_alias; text = alias
      endif
    endif
    if (len(text) == 0) return
    if (count_words(text) /= size(x)) call refuse('['//constant_section(c)//'] '//key//' carries '// &
      itoa(count_words(text))//' value(s) for '//itoa(size(x))//' material(s): give one value per material (- leaves '// &
      'one to the phase file or to properties.dat)', 'IGLOO: a constant needs one value per material')
    p = 1
    do m = 1, size(x)
      call next_word(text, p, field)
      if (trim(field) == '-') cycle
      given(m) = .true.
      if (c <= NREAL) then
        x(m) = number(c, field, '['//constant_section(c)//'] '//key//', material '//itoa(m))
        call check_rule(c, x(m), '['//constant_section(c)//'] '//key//', material '//itoa(m))
      else
        w(m) = field
        call check_word(c, field, '['//constant_section(c)//'] '//key//', material '//itoa(m))
      endif
    enddo
  end subroutine read_ini


  !> The constants on the line of material m, as key=value; 0 (none, off) is "not given". A word that selects a model,
  !  a key that is no constant, one given twice and a value that is not allowed stop the run.
  subroutine read_line(m, line, x, w)
    integer,          intent(in)    :: m
    character(len=*), intent(in)    :: line
    real(R8),         intent(inout) :: x(:)
    character(len=*), intent(inout) :: w(NREAL+1:)
    character(len=wlen) :: tok
    character(len=:), allocatable :: key, value, model
    integer :: p, e, c
    logical :: seen(NCONST)

    seen = .false.
    p = 1
    do
      call next_word(line, p, tok)
      if (len_trim(tok) == 0) exit
      e = index(tok, '=')
      if (e < 2 .or. e == len_trim(tok)) call refuse(material_label(m)//': "'//trim(tok)//'" is not key=value', &
                                                     'IGLOO: malformed material token in the phase file')
      key   = tok(:e-1)
      value = trim(tok(e+1:))
      select case (key)
      case ('evaporation', 'liquid-conduction', 'interface', 'evaporation-interface', 'boiling', 'combustion', &
            'solidification', 'carry', 'breakup')
        model = key
        if (key == 'interface') model = 'evaporation-interface'
        call refuse(material_label(m)//': '//trim(tok)//': the phase file holds constants only; give the model in '// &
                    'input.ini, [IGLOO-Physics] '//model//', one word for all the materials or one per material', &
                    'IGLOO: a model on the material line of the phase file')
      case ('vapour-mass-fraction', 'X-eff')
        call refuse(material_label(m)//': '//key//' '//removed_constant(key), 'IGLOO: a removed constant')
      end select
      do c = 1, NCONST
        if (constant_key(c) == key) exit
      enddo
      if (c > NCONST) call refuse(material_label(m)//': unknown constant "'//key//'" (value "'//value// &
                                  '"); the constants are '//key_list(), &
                                  'IGLOO: unknown per-material key in the phase file')
      if (seen(c)) call refuse(material_label(m)//': '//key//' is given twice', &
                               'IGLOO: a constant given twice on a material line')
      seen(c) = .true.
      if (c <= NREAL) then
        x(c) = number(c, value, material_label(m)//': '//key)
        if (x(c) /= 0._R8) call check_rule(c, x(c), material_label(m)//': '//key)
      elseif (value /= 'none' .and. value /= 'off') then
        w(c) = value
        call check_word(c, value, material_label(m)//': '//key)
      endif
    enddo
  end subroutine read_line


  !> The finite real a word holds. The characters are checked first: a list-directed read takes "1,2" as 1, "2*3" as 3
  !  and leaves x as it was for "/".
  real(R8) function number(c, word, where) result(x)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    integer,          intent(in) :: c
    character(len=*), intent(in) :: word, where
    integer :: ios
    logical :: ok
    x  = 0._R8
    ok = len_trim(word) > 0 .and. verify(trim(word), '0123456789+-.eEdD') == 0
    if (ok) then
      read(word, *, iostat=ios) x
      ok = ios == 0
    endif
    if (ok) ok = ieee_is_finite(x)
    if (.not. ok) call refuse(where//' = '//trim(word)//' is not a finite real number ('//constant_key(c)//')', &
                              'IGLOO: a constant of a material is not one finite real number')
  end function number


  subroutine check_rule(c, x, where)
    integer,          intent(in) :: c
    real(R8),         intent(in) :: x
    character(len=*), intent(in) :: where
    logical :: ok
    select case (trim(table(c)%rule))
    case ('> 0');       ok = x > 0._R8
    case ('>= 0');      ok = x >= 0._R8
    case ('in (0, 3)'); ok = x > 0._R8 .and. x < 3._R8
    case ('in (0, 1]'); ok = x > 0._R8 .and. x <= 1._R8
    case ('in [0, 1]'); ok = x >= 0._R8 .and. x <= 1._R8
    case ('in [0, 1)'); ok = x >= 0._R8 .and. x < 1._R8
    case default;       ok = .false.
    end select
    if (.not. ok) call refuse(where//' = '//rtoa(x)//': '//constant_key(c)//' must be '//trim(table(c)%rule), &
                              'IGLOO: '//constant_key(c)//' must be '//trim(table(c)%rule))
    if (constant_key(c) == 'method' .and. x /= 1._R8 .and. x /= 2._R8 .and. x /= 0._R8) &
      call refuse(where//' = '//rtoa(x)//': the product sizes of TAB are 1 or 2', 'IGLOO: TAB method must be 1 or 2')
  end subroutine check_rule


  subroutine check_word(c, word, where)
    integer,          intent(in) :: c
    character(len=*), intent(in) :: word, where
    if (c == C_RESIDUE .and. trim(word) /= 'on' .and. trim(word) /= 'off') &
      call refuse(where//' = '//trim(word)//': residue is on or off', 'IGLOO: unknown residue token')
    if (c == C_CARRIED .and. trim(word) /= 'none' .and. .not. any(names == word)) &
      call refuse(where//' = '//trim(word)//' is no material of '//phase_file(), &
                  'IGLOO: the carried material is no material of the phase file')
  end subroutine check_word


  !> The constants of the models material m runs, into the material (its models are selected; the latent heat, the
  !  vapour's data, the liquid's conductivity, viscosity and surface tension and the emissivity, which may be columns
  !  of properties.dat, are taken with the table). A constant that the model it belongs to does not read is reported.
  subroutine apply_constants(m, mat)
    use IGLOO_data_phases, only: obj_material
    use IGLOO_Lib_Breakup, only: breakup_constant, BRKTOK_SLOT
    use IGLOO_Mod_MPI,     only: mpi_is_root
    integer,            intent(in)    :: m
    type(obj_material), intent(inout) :: mat
    integer :: c, j
    logical :: unread

    if (mat%evapSelect > 0) then
      call take(C_TBOIL,  mat%Tboil)
      call take(C_PBOIL,  mat%pBoil)
      call take(C_LE,     mat%Le)
      call take(C_ALPHAE, mat%alphaE)
    endif
    if (mat%combSelect > 0) then
      call take(C_QCOMB, mat%qComb)
      call take(C_TBURN, mat%Tburn)
      call take(C_KBURN, mat%Kburn)
      call take(C_NBURN, mat%nBurn)
      call take(C_BETA,  mat%betaPart)
      call take(C_TIGN,  mat%Tign)
      call take(C_DSTOP, mat%dStop)
      call take(C_DBURN, mat%dBurn)
      call take(C_DGEN,  mat%dGen)
    endif
    if (mat%carryOn) then
      if (mat%carryLaw == 0) call take(C_SHARE, mat%carryShare)   ! the law gives its own share
      call take(C_YIELD,  mat%carryYield)
      call take(C_CARRY0, mat%carry0)
      call take(C_DRES,   mat%dRes)
      if (source(C_CARRIED,m) /= FROM_NONE .and. trim(words(C_CARRIED,m)) /= 'none') &
        mat%carriedName = trim(words(C_CARRIED,m))
      mat%resOn = trim(words(C_RESIDUE,m)) == 'on'
      if (mat%carryLaw > 0 .and. source(C_SHARE,m) /= FROM_NONE .and. mpi_is_root) write(*,'(A)') &
        '[WARNING] IGLOO: '//material_label(m)//': share is not read by carry = Gallier21, which gives its own'
    elseif (mat%combSelect > 0 .and. source(C_CARRIED,m) /= FROM_NONE .and. trim(words(C_CARRIED,m)) /= 'none') then
      if (mpi_is_root) write(*,'(A)') '[WARNING] IGLOO: '//material_label(m)//': carried = '// &
        trim(words(C_CARRIED,m))//' is given, and the burning drop carries nothing: [IGLOO-Physics] carry is none for it'
    endif
    if (mat%solidSelect > 0) then
      call take(C_TMELT,  mat%Tmelt)
      call take(C_HFUS,   mat%hFus)
      call take(C_CPSOL,  mat%cpSol)
      call take(C_TNUC,   mat%Tnuc)
      call take(C_RHOSOL, mat%rhoSol)
    endif
    if (mat%brkupSelect > 0) then
      do c = C_RHOSOL + 1, NREAL
        if (source(c,m) == FROM_NONE) cycle
        j = breakup_constant(mat%brkupSelect, constant_key(c))
        unread = j == 0
        if (unread) then
          if (mpi_is_root) write(*,'(A)') '[WARNING] IGLOO: '//material_label(m)//': '//constant_key(c)// &
                                          ' is not read by breakup = '//trim(mat%brkupWord)
          cycle
        endif
        if (BRKTOK_SLOT(j) == 0) then
          if (values(c,m) == 0._R8) call refuse(material_label(m)//': method = 0: the product sizes of TAB are '// &
                                                '1 or 2', 'IGLOO: TAB method must be 1 or 2')
          mat%bpMethod = nint(values(c,m))
        elseif (constant_key(c) == 'WeCrit') then
          mat%bp(BRKTOK_SLOT(j)) = 2._R8*values(c,m)
        else
          mat%bp(BRKTOK_SLOT(j)) = values(c,m)
        endif
      enddo
    endif

  contains

    subroutine take(k, field)
      integer,  intent(in)    :: k
      real(R8), intent(inout) :: field
      if (source(k,m) /= FROM_NONE) field = values(k,m)
    end subroutine take

  end subroutine apply_constants


  !> Stops unless input.ini or the phase file gives constant c of material m, which its model needs; column: the
  !  column of properties.dat that could have given it.
  subroutine require(m, c, model, column)
    integer,          intent(in)           :: m, c
    character(len=*), intent(in)           :: model
    character(len=*), intent(in), optional :: column
    character(len=:), allocatable :: places
    if (constant_source(c, m) /= FROM_NONE) return
    places = 'in ['//constant_section(c)//'] of input.ini, on the material line'
    if (present(column)) places = places//', or as the '//column//' column of properties.dat'
    call refuse(material_label(m)//': '//model//' requires '//constant_key(c)//', which is not given: give it '// &
                places, 'IGLOO: '//model//' requires '//constant_key(c))
  end subroutine require


  !> The constants given for each material, with the file each comes from (rank 0).
  subroutine print_constants()
    use IGLOO_Mod_MPI, only: mpi_is_root
    integer :: c, m
    character(len=:), allocatable :: text
    if (.not. allocated(source) .or. .not. mpi_is_root) return
    do m = 1, size(source, 2)
      if (all(source(:,m) == FROM_NONE)) cycle
      write(*,'(A)') '  >> constants of material '//itoa(m)//' ('//trim(names(m))//'):'
      do c = 1, NCONST
        if (source(c,m) == FROM_NONE) cycle
        if (c <= NREAL) then
          text = rtoa(values(c,m))
        else
          text = trim(words(c,m))
        endif
        write(*,'(A)') '       '//table(c)%key//' '//text//'  '//merge_text(source(c,m) == FROM_INI)
      enddo
    enddo

  contains

    function merge_text(fromIni) result(txt)
      logical, intent(in) :: fromIni
      character(len=:), allocatable :: txt
      if (fromIni) then
        txt = 'input.ini'
      else
        txt = phase_file()
      endif
    end function merge_text

  end subroutine print_constants


  !> Where the value of constant c of material m comes from (FROM_NONE before resolve_constants).
  pure integer function constant_source(c, m)
    integer, intent(in) :: c, m
    constant_source = FROM_NONE
    if (allocated(source)) constant_source = source(c, m)
  end function constant_source


  !> The value of constant c of material m, 0 when it is not given.
  pure real(R8) function constant_value(c, m)
    integer, intent(in) :: c, m
    constant_value = 0._R8
    if (allocated(values)) constant_value = values(c, m)
  end function constant_value


  !> Why a constant that was removed is no longer given, for the keys vapour-mass-fraction and X-eff; '' for any other.
  function removed_constant(key) result(why)
    character(len=*), intent(in)  :: key
    character(len=:), allocatable :: why
    select case (key)
    case ('vapour-mass-fraction', 'Yinf')
      why = 'was removed: the vapour in the gas around the parcels is the gas''s own, taken from its species when a '// &
            'coupler (hydra) gives them; IGLOO alone takes a dry gas. To switch evaporation off, set '// &
            '[IGLOO-Physics] evaporation = none'
    case ('X-eff')
      why = 'was removed: Beckstead takes the oxidiser of the gas around the parcels, from its species when a '// &
            'coupler (hydra) gives them; IGLOO alone takes X = 1. K-burn is the rate in pure oxidiser: a K-burn '// &
            'tuned with X-eff < 1 must be multiplied by it'
    case default
      why = ''
    end select
  end function removed_constant


  function constant_key(c) result(txt)
    integer, intent(in) :: c
    character(len=:), allocatable :: txt
    txt = trim(table(c)%key)
  end function constant_key


  !> The section of input.ini that holds constant c.
  function constant_section(c) result(txt)
    integer, intent(in) :: c
    character(len=:), allocatable :: txt
    txt = 'IGLOO-'//trim(table(c)%group)
  end function constant_section


  function phase_file() result(txt)
    use IGLOO_variables, only: IGLOO_phase_prefix
    character(len=:), allocatable :: txt
    txt = 'INPUT/'//trim(IGLOO_phase_prefix)//'phase.txt'
  end function phase_file


  function material_label(m) result(txt)
    integer, intent(in) :: m
    character(len=:), allocatable :: txt
    txt = phase_file()//', material '//itoa(m)//' ('//trim(names(m))//')'
  end function material_label


  !> The constants, or those of one group.
  function key_list(group) result(txt)
    character(len=*), intent(in), optional :: group
    character(len=:), allocatable :: txt
    integer :: c
    txt = ''
    do c = 1, NCONST
      if (present(group)) then
        if (trim(table(c)%group) /= group) cycle
      endif
      if (len(txt) > 0) txt = txt//', '
      txt = txt//constant_key(c)
    enddo
  end function key_list


  !> The text of a key of a section, '' when it is absent.
  function ini_text(ini, section, key) result(txt)
    use finer, only: file_ini
    type(file_ini),   intent(in) :: ini
    character(len=*), intent(in) :: section, key
    character(len=:), allocatable :: txt
    integer :: error
    txt = ''
    if (ini%index(section_name=section, option_name=key) == 0) return
    call ini%get_string(section_name=section, option_name=key, val=txt, error=error)
    if (error /= 0) txt = ''
    txt = trim(adjustl(txt))
  end function ini_text


  !> The next blank-separated word of str from position p on ('' at the end); p is left after it.
  subroutine next_word(str, p, word)
    character(len=*), intent(in)    :: str
    integer,          intent(inout) :: p
    character(len=*), intent(out)   :: word
    integer :: q, n

    n = len_trim(str)
    word = ''
    do while (p <= n)
      if (str(p:p) /= ' ' .and. str(p:p) /= achar(9)) exit
      p = p + 1
    enddo
    if (p > n) return
    q = p
    do while (q <= n)
      if (str(q:q) == ' ' .or. str(q:q) == achar(9)) exit
      q = q + 1
    enddo
    word = str(p:q-1)
    p = q
  end subroutine next_word


  integer function count_words(str) result(n)
    character(len=*), intent(in) :: str
    character(len=1) :: word
    integer :: p
    n = 0
    p = 1
    do
      call next_word(str, p, word)
      if (len_trim(word) == 0) exit
      n = n + 1
    enddo
  end function count_words


  function itoa(i) result(txt)
    integer, intent(in) :: i
    character(len=:), allocatable :: txt
    character(len=16) :: buf
    write(buf, '(I0)') i
    txt = trim(buf)
  end function itoa


  function rtoa(x) result(txt)
    real(R8), intent(in) :: x
    character(len=:), allocatable :: txt
    character(len=16) :: buf
    write(buf, '(ES12.5)') x
    txt = trim(adjustl(buf))
  end function rtoa


  !> The reason on the standard output (every rank), then the stop: what is its message.
  subroutine refuse(why, what)
    character(len=*), intent(in) :: why, what
    write(*,'(A)') ' [ERROR] '//why
    error stop what
  end subroutine refuse

end module IGLOO_Material_Constants
