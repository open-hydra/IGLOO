program test_material_constants
    !
    ! The constants of the materials (IGLOO_Material_Constants) and their models (IGLOO_IO_INI:
    ! select_material_models, finalize_material_models), driven on input.ini texts, material lines and obj_material
    ! built here: no input file.
    !
    !   MC1  each of the 51 real constants alone, on the line and in its section of input.ini: its source and its
    !        value, every other constant not given. The table of sections is this test's own
    !   MC2  where a value comes from, two materials: input.ini wins, - leaves it to the line, 0 is a value in
    !        input.ini and "not given" on the line; the alias Tboil
    !   MC3  the two words, carried and residue: none and off are "not given" on the line, values in input.ini
    !   MC4  the full line ATLAS writes (every constant) on a material whose models are all off: every field keeps
    !        its type's default (a share on the line must not turn the carrying model on)
    !   MC5  the same line with one model on at a time: the model's fields take their literals, the others' do not;
    !        carry = Gallier21 takes no share
    !   MC6  each of the 23 breakup constants on a material of its model: its slot alone moves (WeCrit doubled, method
    !        sets bpMethod); a constant of another model moves nothing
    !   MC7  the published defaults of the five breakup models (this test's own table); TAB's product-size scale
    !   MC8  the models: every word, one for all the materials or one each, the words beyond the materials, a material
    !        with 0 groups, combustion over evaporation
    !   MC9  T-nuc: 0.8 T-melt when it is not given or 0, else its value
    !
    ! Equality is exact: the reader's list-directed read and the compiler's literal both round the same decimal
    ! string correctly.
    !
    use, intrinsic :: iso_fortran_env, only: R8 => real64
    use finer,             only: file_ini
    use IGLOO_data_phases, only: obj_material
    use IGLOO_IO_INI,      only: select_material_models, finalize_material_models, read_breakup_constants
    use IGLOO_Lib_Breakup, only: breakup_constant
    use IGLOO_Material_Constants
    use IGLOO_variables,   only: nm, evaporation_word, interface_word, liquid_word, boiling_word, combustion_word, &
                                 carry_word, solidification_word, breakup_word
    implicit none

    integer, parameter :: NR = 51, NF = 26
    character(len=*), parameter :: nl = new_line('a')
    character(len=20), parameter :: KEY(NR) = [character(len=20) :: &
        'emissivity', 'latent-heat', 'k-liq', 'mu-liq', 'sigma', &
        'vapour-molar-mass', 'vapour-specific-heat', 'boiling-temperature', 'boiling-pressure', 'lewis-number', &
        'vapour-mass-fraction', 'alpha-e', &
        'q-comb', 'T-burn', 'K-burn', 'n-burn', 'X-eff', 'beta-part', 'T-ign', 'd-stop', 'd-burnout', 'd-gen', &
        'share', 'yield', 'carried-0', 'd-residue', &
        'T-melt', 'h-fus', 'cp-solid', 'T-nuc', 'rho-solid', &
        'Cd', 'B', 'WeBag', 'Cb', 'Cstrip', 'Cs', &
        'B0', 'B1', 'Ctau', 'CRT', 'mShedLim', 'WeLimit', &   ! Reitz-KHRT
        'Comega', 'Cmu', 'WeCrit', 'method', 'n', 'k1', 'k2', 'WeTrans']
    !> the last constant of each section
    integer,           parameter :: LAST(5) = [5, 12, 26, 31, 51]
    character(len=20), parameter :: SEC(5)  = [character(len=20) :: 'IGLOO-Phase', 'IGLOO-Evaporation', &
        'IGLOO-Combustion', 'IGLOO-Solidification', 'IGLOO-Breakup']
    character(len=12), parameter :: VAL(NR) = [character(len=12) :: &
        '0.75', '2260000', '0.125', '0.0009765625', '0.0625', &
        '18.5', '1900', '373.25', '202650', '1.25', '0.03125', '0.5', &
        '31000000', '1363', '4.5e-07', '1.5', '0.5', '0.25', '2100', '6e-05', '1e-07', '3e-06', &
        '0.375', '1.75', '0.125', '5e-06', &
        '2300', '1070000', '1300', '1900', '3660', &
        '1.25', '0.125', '7.5', '3.25', '0.625', '8', '0.5', '40', '1.5', '0.25', '0.0625', '12', '10', '4.5', &
        '7', '1', '2.75', '0.3', '0.15', '100']
    real(R8), parameter :: LIT(NR) = [ &
        0.75_R8, 2260000._R8, 0.125_R8, 0.0009765625_R8, 0.0625_R8, &
        18.5_R8, 1900._R8, 373.25_R8, 202650._R8, 1.25_R8, 0.03125_R8, 0.5_R8, &
        31000000._R8, 1363._R8, 4.5e-07_R8, 1.5_R8, 0.5_R8, 0.25_R8, 2100._R8, 6e-05_R8, 1e-07_R8, 3e-06_R8, &
        0.375_R8, 1.75_R8, 0.125_R8, 5e-06_R8, &
        2300._R8, 1070000._R8, 1300._R8, 1900._R8, 3660._R8, &
        1.25_R8, 0.125_R8, 7.5_R8, 3.25_R8, 0.625_R8, 8._R8, 0.5_R8, 40._R8, 1.5_R8, 0.25_R8, 0.0625_R8, 12._R8, &
        10._R8, 4.5_R8, 7._R8, 1._R8, 2.75_R8, 0.3_R8, 0.15_R8, 100._R8]

    !> the fields apply_constants fills: the constant of each (its index in KEY), and its model
    !  (1 evaporation, 2 combustion, 3 carry, 4 solidification)
    integer, parameter :: FC(NF) = [8, 9, 10, 11, 12,  13, 14, 15, 16, 17, 18, 19, 20, 21, 22,  23, 24, 25, 26, &
                                    27, 28, 29, 30, 31,  0, 0]
    integer, parameter :: FM(NF) = [1, 1, 1, 1, 1,  2, 2, 2, 2, 2, 2, 2, 2, 2, 2,  3, 3, 3, 3,  4, 4, 4, 4, 4,  3, 3]

    !> breakup constants: key (its index in KEY), model, slot (0: bpMethod), stored value (the two WeCrit doubled)
    integer, parameter :: NT = 23
    integer, parameter :: TKEY(NT)  = [32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48, &
                                       49, 50, 46, 51, 44, 45]
    integer, parameter :: TMOD(NT)  = [1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 3, 3, 4, 4, 4, 4, 4, 5, 5, 5, 5, 5, 5]
    integer, parameter :: TSLOT(NT) = [1, 2, 1, 2, 3, 4, 1, 2, 3, 4, 5, 6, 1, 2, 3, 0, 4, 1, 2, 3, 4, 5, 6]
    character(len=14), parameter :: MWORD(5) = [character(len=14) :: 'Pilch-Erdman', 'Reitz-Diawakar', &
        'Reitz-KHRT', 'TAB', 'ETAB']
    integer, parameter :: NBP(5) = [2, 4, 6, 4, 6]
    !> the published defaults by slot (rows) and model (columns), the two WeCrit stored doubled: the test's own
    real(R8), parameter :: DEFS(6, 5) = reshape([ &
        1._R8,     0.116_R8,     0._R8,  0._R8,    0._R8,   0._R8, &
        6._R8,     acos(-1._R8), 0.5_R8, 20._R8,   0._R8,   0._R8, &
        0.61_R8,   20._R8,       1._R8,  0.1_R8,   0.03_R8, 6._R8, &
        8._R8,     5._R8,        12._R8, 3.5_R8,   0._R8,   0._R8, &
        0.2222_R8, 0.2222_R8,    12._R8, 80._R8,   8._R8,   5._R8], [6, 5])

    type(obj_material) :: mat
    character(len=:), allocatable :: full, none
    real(R8), allocatable :: bpex(:)
    real(R8) :: got(NF), def(NF), ex(NF)
    integer  :: nbad, i, j, k, s, mex
    logical  :: ok

    nbad = 0
    none = ''

    ! ---- MC1: each real constant alone --------------------------------------------------------------
    do i = 1, NR
        call resolve1(none, trim(KEY(i))//'='//trim(VAL(i)))
        ok = trim(constant_key(index_of(i))) == trim(KEY(i)) .and. only(index_of(i), FROM_PHASE) &
             .and. constant_value(index_of(i), 1) == LIT(i)
        call check(ok, 'MC1 '//trim(KEY(i))//'='//trim(VAL(i))//' on the line', nbad)
        call resolve1('['//trim(section_of(i))//']'//nl//trim(KEY(i))//' = '//trim(VAL(i))//nl, none)
        ok = constant_section(index_of(i)) == trim(section_of(i)) .and. only(index_of(i), FROM_INI) &
             .and. constant_value(index_of(i), 1) == LIT(i)
        call check(ok, 'MC1 ['//trim(section_of(i))//'] '//trim(KEY(i))//' = '//trim(VAL(i)), nbad)
    end do

    ! ---- MC2: where a value comes from ----------------------------------------------------------------
    call resolve2('[IGLOO-Solidification]'//nl//'T-melt = - 2300   ; the first from the phase file'//nl, &
                  'T-melt=2000 h-fus=0', 'T-melt=2100 h-fus=1070000')
    call check(constant_source(C_TMELT,1) == FROM_PHASE .and. constant_value(C_TMELT,1) == 2000._R8, &
               'MC2 - in input.ini: the value of the line', nbad)
    call check(constant_source(C_TMELT,2) == FROM_INI .and. constant_value(C_TMELT,2) == 2300._R8, &
               'MC2 both: the value of input.ini', nbad)
    call check(constant_source(C_HFUS,1) == FROM_NONE .and. constant_source(C_HFUS,2) == FROM_PHASE, &
               'MC2 h-fus=0 on the line: not given; h-fus=1070000: given', nbad)
    call resolve2('[IGLOO-Combustion]'//nl//'q-comb = 0 -'//nl, 'q-comb=1e6', 'q-comb=0')
    call check(constant_source(C_QCOMB,1) == FROM_INI .and. constant_value(C_QCOMB,1) == 0._R8, &
               'MC2 q-comb = 0 in input.ini: a value, over that of the line', nbad)
    call check(constant_source(C_QCOMB,2) == FROM_NONE, 'MC2 - in input.ini and 0 on the line: not given', nbad)
    call resolve2('[IGLOO-Evaporation]'//nl//'Tboil = 350 360'//nl, none, 'boiling-temperature=373.15')
    call check(constant_source(C_TBOIL,1) == FROM_INI .and. constant_value(C_TBOIL,1) == 350._R8 .and. &
               constant_value(C_TBOIL,2) == 360._R8, 'MC2 the alias Tboil of boiling-temperature', nbad)
    call resolve2('[IGLOO-Phase]'//nl//'emissivity = 0.5 0.25'//nl//'[ICE-Phase]'//nl//'latent-heat = 1 2 3'//nl, &
                  none, none)
    call check(constant_value(C_EMISS,2) == 0.25_R8 .and. constant_source(C_LV,1) == FROM_NONE, &
               'MC2 the sections of another solver are not read', nbad)

    ! ---- MC3: the two words -----------------------------------------------------------------------------
    call resolve2(none, 'carried=B residue=on', 'carried=none residue=off')
    call check(constant_source(C_CARRIED,1) == FROM_PHASE .and. constant_source(C_RESIDUE,1) == FROM_PHASE .and. &
               constant_source(C_CARRIED,2) == FROM_NONE  .and. constant_source(C_RESIDUE,2) == FROM_NONE, &
               'MC3 the words on the line; none and off are not given', nbad)
    call carrying(mat, 'constant')
    call apply_constants(1, mat)
    call check(trim(mat%carriedName) == 'B' .and. mat%resOn, 'MC3 carried=B residue=on on the material', nbad)
    call resolve2('[IGLOO-Combustion]'//nl//'carried = none -'//nl//'residue = off -'//nl, 'carried=B residue=on', none)
    call carrying(mat, 'constant')
    call apply_constants(1, mat)
    call check(constant_source(C_CARRIED,1) == FROM_INI .and. len_trim(mat%carriedName) == 0 .and. .not. mat%resOn, &
               'MC3 none and off in input.ini win over the line', nbad)

    ! ---- MC4: the full line with every model off ----------------------------------------------------------
    full = ''
    do i = 1, NR
        full = full//' '//trim(KEY(i))//'='//trim(VAL(i))
    end do
    full = full//' carried=A residue=on'
    call resolve1(none, full)
    call fresh(mat)
    def = fields(mat)
    call apply_constants(1, mat)
    call finalize_material_models(1, mat)
    call check(all(fields(mat) == def) .and. mat%carryShare == 0._R8 .and. len_trim(mat%carriedName) == 0 .and. &
               .not. mat%resOn .and. mat%rhoSol == 0._R8 .and. .not. allocated(mat%bp), &
               'MC4 every constant on the line, every model off: the material keeps its defaults', nbad)

    ! ---- MC5: one model on at a time -------------------------------------------------------------------------
    do k = 1, 4
        call fresh(mat)
        select case (k)
        case (1); mat%evapSelect = 2
        case (2); mat%combSelect = 1
        case (3); mat%carryOn = .true.
        case (4); mat%solidSelect = 1
        end select
        call apply_constants(1, mat)
        ex = def
        do j = 1, NF
            if (FM(j) == k .and. FC(j) > 0) ex(j) = LIT(FC(j))
        end do
        if (k == 3) ex(NF-1:NF) = 1._R8
        got = fields(mat)
        call check(all(got == ex), 'MC5 one model on ('//itoa(k)//'): its constants and no others', nbad)
        do j = 1, NF
            if (got(j) /= ex(j)) write(*,'(a,i0,2(a,es24.16))') '        field ', j, ': ', got(j), ' expected ', ex(j)
        end do
    end do
    call carrying(mat, 'Gallier21')
    call apply_constants(1, mat)
    call check(mat%carryLaw == 1 .and. mat%carryShare == 0._R8 .and. mat%carryYield == 1.75_R8, &
               'MC5 carry = Gallier21: the share of the line is not read, its yield is', nbad)

    ! ---- MC6: the breakup constants ----------------------------------------------------------------------------
    do i = 1, NT
        s = TMOD(i)
        call resolve1(none, trim(KEY(TKEY(i)))//'='//trim(VAL(TKEY(i))))
        call breaking(mat, s)
        bpex = DEFS(1:NBP(s), s)
        mex  = merge(2, 1, s == 4)
        call apply_constants(1, mat)
        if (TSLOT(i) == 0) then
            mex = nint(LIT(TKEY(i)))
        elseif (trim(KEY(TKEY(i))) == 'WeCrit') then
            bpex(TSLOT(i)) = 2._R8*LIT(TKEY(i))
        else
            bpex(TSLOT(i)) = LIT(TKEY(i))
        end if
        call check(all(mat%bp == bpex) .and. mat%bpMethod == mex, 'MC6 '//trim(MWORD(s))//' '// &
                   trim(KEY(TKEY(i)))//'='//trim(VAL(TKEY(i)))//': its slot alone', nbad)
    end do
    call resolve1(none, 'Comega=10')
    call breaking(mat, 3)
    call apply_constants(1, mat)
    call check(all(mat%bp == DEFS(1:6,3)) .and. breakup_constant(3, 'Comega') == 0, &
               'MC6 Reitz-KHRT with Comega=10, which it does not read: nothing moves (a warning)', nbad)

    ! ---- MC7: the defaults, and TAB's scale -----------------------------------------------------------------------
    call resolve1(none, none)
    do s = 1, 5
        call breaking(mat, s)
        call apply_constants(1, mat)
        call finalize_material_models(1, mat)
        ok = size(mat%bp) == NBP(s)
        if (ok) ok = all(mat%bp == DEFS(1:NBP(s), s))
        ok = ok .and. mat%bpMethod == merge(2, 1, s == 4)
        if (s == 4) ok = ok .and. abs(mat%bpScale - gamma(1._R8 + 2._R8/3.5_R8)/gamma(1._R8 + 3._R8/3.5_R8)) <= 1e-15_R8
        call check(ok, 'MC7 '//trim(MWORD(s))//': every constant its published default', nbad)
    end do
    call resolve1(none, 'n=4')
    call breaking(mat, 4)
    call apply_constants(1, mat)
    call finalize_material_models(1, mat)
    call check(abs(mat%bpScale - gamma(1.5_R8)/gamma(1.75_R8)) <= 1e-15_R8, &
               'MC7 TAB n=4 under method 2: bpScale = Gamma(1.5)/Gamma(1.75)', nbad)
    call resolve1(none, 'n=4 method=1')
    call breaking(mat, 4)
    call apply_constants(1, mat)
    call finalize_material_models(1, mat)
    call check(mat%bpScale == 1._R8 .and. mat%bpMethod == 1, 'MC7 TAB n=4 method=1: bpScale = 1', nbad)

    ! ---- MC8: the models ---------------------------------------------------------------------------------------------
    nm = 2
    call default_words()
    call select2(1)
    call check(mat%evapSelect == 0 .and. mat%liqSelect == 0 .and. mat%intfSelect == 0 .and. mat%boilSelect == 0 .and. &
               mat%combSelect == 0 .and. mat%solidSelect == 0 .and. mat%brkupSelect == 0 .and. .not. mat%carryOn, &
               'MC8 no key: every model off', nbad)
    evaporation_word = 'd2-law CEM';  call pair(1, 1, 2, 'd2-law CEM')
    evaporation_word = 'CEM-B ASM';   call pair(1, 3, 4, 'CEM-B ASM')
    evaporation_word = 'TC none';     call pair(1, 5, 0, 'TC none')
    evaporation_word = 'TC';          call pair(1, 5, 5, 'TC for both')
    evaporation_word = 'NoEvaporation CEM none TC'; call pair(1, 0, 2, 'the words beyond the materials are ignored')
    call default_words()
    liquid_word = 'P2T ITC';          call pair(2, 1, 0, 'P2T ITC')
    interface_word = 'VLE LK';        call pair(3, 0, 1, 'VLE LK')
    boiling_word = 'ZGR clamp';       call pair(4, 1, 0, 'ZGR clamp')
    combustion_word = 'Beckstead direct'; call pair(5, 1, 2, 'Beckstead direct')
    solidification_word = 'off on';   call pair(6, 0, 1, 'off on')
    breakup_word = 'TAB none';        call pair(7, 4, 0, 'TAB none')
    breakup_word = 'NoBreakup ETAB';  call pair(7, 0, 5, 'NoBreakup ETAB')
    carry_word = 'constant Gallier21'
    call select2(1);  ok = mat%carryOn .and. mat%carryLaw == 0
    call select2(1, second=.true.);  ok = ok .and. mat%carryOn .and. mat%carryLaw == 1
    call check(ok, 'MC8 carry = constant Gallier21', nbad)
    call default_words()
    combustion_word = 'Beckstead';  carry_word = 'constant'
    call select2(0)
    ok = mat%combSelect == 0 .and. .not. mat%carryOn
    call select2(1)
    call check(ok .and. mat%combSelect == 1 .and. mat%carryOn, &
               'MC8 one word for all: a material with 0 groups neither burns nor carries', nbad)
    combustion_word = 'Beckstead none'
    call select2(0)
    call check(mat%combSelect == 1, 'MC8 its own word: a material with 0 groups takes it', nbad)
    evaporation_word = 'CEM'
    call select2(1)
    call check(mat%evapSelect == 0 .and. mat%combSelect == 1, 'MC8 combustion with evaporation: no evaporation', nbad)

    ! ---- MC9: T-nuc --------------------------------------------------------------------------------------------------
    call resolve1(none, 'T-melt=2300')
    call fresh(mat);  mat%solidSelect = 1
    call apply_constants(1, mat);  call finalize_material_models(1, mat)
    call check(mat%Tnuc == 0.8_R8*mat%Tmelt .and. mat%Tmelt == 2300._R8, 'MC9 T-nuc not given: 0.8 T-melt', nbad)
    call resolve1('[IGLOO-Solidification]'//nl//'T-nuc = 0'//nl, 'T-melt=2300 T-nuc=1900')
    call fresh(mat);  mat%solidSelect = 1
    call apply_constants(1, mat);  call finalize_material_models(1, mat)
    call check(mat%Tnuc == 0.8_R8*mat%Tmelt, 'MC9 T-nuc = 0 in input.ini: 0.8 T-melt', nbad)
    call resolve1(none, 'T-melt=2300 T-nuc=1900')
    call fresh(mat);  mat%solidSelect = 1
    call apply_constants(1, mat);  call finalize_material_models(1, mat)
    call check(mat%Tnuc == 1900._R8, 'MC9 T-nuc=1900 kept', nbad)

    write(*,*)
    if (nbad == 0) then
        write(*,'(a)') '[PASS] test_material_constants: every constant from its place, every model its own'
    else
        write(*,'(a,i0,a)') '[FAIL] test_material_constants: ', nbad, ' check(s) failed'
        error stop 1
    end if

contains

    !> The constants of one material A from an input.ini text and its line.
    subroutine resolve1(ini, line)
        character(len=*), intent(in) :: ini, line
        type(file_ini) :: f
        character(len=20)   :: names(1)
        character(len=2048) :: lines(1)
        names = 'A'
        lines = line
        call f%load(source='[other]'//nl//'x = 1'//nl//ini)
        call resolve_constants(f, names, lines)
    end subroutine resolve1

    !> The same for two materials, A and B.
    subroutine resolve2(ini, line1, line2)
        character(len=*), intent(in) :: ini, line1, line2
        type(file_ini) :: f
        character(len=20)  :: names(2)
        character(len=200) :: lines(2)
        names = ['A', 'B']
        lines(1) = line1
        lines(2) = line2
        call f%load(source='[other]'//nl//'x = 1'//nl//ini)
        call resolve_constants(f, names, lines)
    end subroutine resolve2

    !> The module's index of constant i of this test.
    integer function index_of(i)
        integer, intent(in) :: i
        index_of = i
    end function index_of

    function section_of(i) result(txt)
        integer, intent(in) :: i
        character(len=20) :: txt
        txt = SEC(count(LAST < i) + 1)
    end function section_of

    !> Constant c of material 1 has this source, and no other constant is given.
    logical function only(c, from)
        integer, intent(in) :: c, from
        integer :: q
        only = constant_source(c, 1) == from
        do q = 1, C_RESIDUE
            if (q /= c) only = only .and. constant_source(q, 1) == FROM_NONE
        end do
    end function only

    subroutine fresh(m)
        type(obj_material), intent(out) :: m
        m%ngroups = 1
        m%matName = 'A'
        m%evapWord = ' '
        m%brkupWord = ' '
    end subroutine fresh

    subroutine carrying(m, word)
        type(obj_material), intent(out) :: m
        character(len=*),   intent(in)  :: word
        call fresh(m)
        m%combSelect = 1
        m%carryOn    = .true.
        m%carryLaw   = merge(1, 0, word == 'Gallier21')
    end subroutine carrying

    !> A material of breakup model s, its constants at their defaults.
    subroutine breaking(m, s)
        type(obj_material), intent(out) :: m
        integer,            intent(in)  :: s
        call fresh(m)
        m%brkupSelect = s
        m%brkupWord   = MWORD(s)
        call read_breakup_constants(s, m%bp, m%bpMethod, m%bpScale)
    end subroutine breaking

    !> The fields apply_constants fills, in the order of FC; the last two are carried and residue.
    function fields(m) result(r)
        type(obj_material), intent(in) :: m
        real(R8) :: r(NF)
        r = [m%Tboil, m%pBoil, m%Le, m%Yinf, m%alphaE, &
             m%qComb, m%Tburn, m%Kburn, m%nBurn, m%Xeff, m%betaPart, m%Tign, m%dStop, m%dBurn, m%dGen, &
             m%carryShare, m%carryYield, m%carry0, m%dRes, &
             m%Tmelt, m%hFus, m%cpSol, m%Tnuc, m%rhoSol, &
             merge(1._R8, 0._R8, trim(m%carriedName) == 'A'), merge(1._R8, 0._R8, m%resOn)]
    end function fields

    subroutine default_words()
        evaporation_word = 'none'; interface_word = 'VLE'; liquid_word = 'ITC'; boiling_word = 'clamp'
        combustion_word = 'none'; carry_word = 'none'; solidification_word = 'off'; breakup_word = 'none'
    end subroutine default_words

    !> The models of material 1 (or the second) with this number of groups, into mat.
    subroutine select2(groups, second)
        integer, intent(in)           :: groups
        logical, intent(in), optional :: second
        integer :: i
        i = 1
        if (present(second)) i = 2
        call fresh(mat)
        mat%ngroups = groups
        call select_material_models(i, mat)
    end subroutine select2

    !> Model key k gives the two materials these selectors.
    subroutine pair(k, first, second, label)
        integer,          intent(in) :: k, first, second
        character(len=*), intent(in) :: label
        integer :: a, b
        call select2(1);                 a = selector(k)
        call select2(1, second=.true.);  b = selector(k)
        call check(a == first .and. b == second, 'MC8 '//label//' -> '//itoa(first)//' '//itoa(second), nbad)
        call default_words()
    end subroutine pair

    integer function selector(k)
        integer, intent(in) :: k
        select case (k)
        case (1); selector = mat%evapSelect
        case (2); selector = mat%liqSelect
        case (3); selector = mat%intfSelect
        case (4); selector = mat%boilSelect
        case (5); selector = mat%combSelect
        case (6); selector = mat%solidSelect
        case default; selector = mat%brkupSelect
        end select
    end function selector

    function itoa(n) result(s)
        integer, intent(in) :: n
        character(len=:), allocatable :: s
        character(len=12) :: buf
        write(buf,'(i0)') n
        s = trim(buf)
    end function itoa

    subroutine check(cond, name, nbad)
        logical,          intent(in)    :: cond
        character(len=*), intent(in)    :: name
        integer,          intent(inout) :: nbad
        if (cond) then
            write(*,'(a,a)') '  [PASS] ', name
        else
            write(*,'(a,a)') '  [FAIL] ', name
            nbad = nbad + 1
        end if
    end subroutine check

end program test_material_constants
