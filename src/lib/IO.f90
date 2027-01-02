module IGLOO_IO
  use, intrinsic :: iso_fortran_env, only : R8 => real64
  use IGLOO_variables, only: threshold
  implicit none
  private
  public:: read_TECsolfile
  public:: read_cdp_bc_file
  public:: read_cdp_properties
  public:: write_outfield
  public:: source_orion
  public:: euler_orion
  public:: write_wallfield
  public:: merge_rank_particle_files
  public:: merge_sorted_stream
  public:: shard_name

contains

  !> The materials: the phase file (one line each, "<name> <groups> [key=value ...]", the pairs being its
  !  constants), the models of [IGLOO-Physics], the constants each needs (IGLOO_Material_Constants: input.ini, else
  !  the line) and properties.dat (columns named by its VARIABLES line: cp, rho, h, an optional Psat and its pair's
  !  Lv, Mv, Cpv, optional Sigma, Viscosity, Conductivity and Emissivity; column_used: a column or its constant).
  subroutine read_cdp_properties(prefix,material)
    use, intrinsic :: iso_fortran_env, only : R8 => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use IGLOO_variables,       only: nm, phaseChange
    use IGLOO_data_phases,     only: obj_material
    use IGLOO_Lib_Properties,  only: Tmin, Tmax, ntok_max, tok_len, nzone_max, TAB_OK, PSAT_OK, PSAT_ABSENT, &
                                     read_variables_line, classify_table_tokens, scan_rows, &
                                     check_table_nodes, check_table_columns, validate_psat_column, &
                                     table_reason, psat_reason, VAP_OK, VAP_ABSENT, validate_vapour_columns, &
                                     vapour_reason, tableValue, COL_OK, COL_ABSENT, validate_positive_column, &
                                     column_reason
    use IGLOO_IO_INI,          only: fini, select_material_models, finalize_material_models, &
                                     read_breakup_constants, refuse_models_file
    use IGLOO_Material_Constants
    use IGLOO_Mod_MPI,         only: mpi_is_root, stop_text
    use Lib_ORION_data
    use Lib_Tecplot
    use IGLOO_Lib_Evaporation, only: Patm, Ru, invTboil_at, COMB_BECKSTEAD, COMB_DIRECT
    implicit none
    character(len=32),  intent(in)  :: prefix
    type(obj_material), intent(out), allocatable :: material(:)
    integer            :: ios, unit, i, p
    character(len=4096) :: wholestring
    character(len=4096), allocatable :: lines(:)      !> the rest of each material line, its constants
    character(len=20),   allocatable :: matNames(:)
    character(len=:),    allocatable :: model
    character(len=128) :: tok
    character(len=8)   :: hDatum
    type(orion_data)   :: orion
    character(len=512)     :: tablefile
    character(len=tok_len) :: tokens(ntok_max)
    integer                :: ntok, icp, irho, ih, ips, code, Ni, i0
    integer                :: ilv, imv, icpv, isig, imu, ikl, ieps, nCut
    integer                :: nzone, nsize, ndata, ntrail, badline, nannounced(nzone_max), nrows(nzone_max)
    logical                :: relative, found, exists, given
    real(R8)               :: ratio
    real(R8), allocatable  :: colLv(:), colMv(:), colCpv(:), colPs(:)   !> a material's vapour columns, 0 if absent
    character(len=16)      :: vapNames

    open(newunit=unit,file='INPUT/'//trim(prefix)//'phase.txt',status='old',iostat=ios)
    if (ios/=0) then
      write(*,*) ' [ERROR] cannot open INPUT/'//trim(prefix)//'phase.txt: its name comes from phase in [IGLOO-Parameters]'
      error stop 'IGLOO: cannot open the phase file'
    endif
    ios = 0; nm = -1
    read(unit,*)!skip first line
    !> Counting materials
    do while(ios==0)
      read(unit,'(A)',iostat=ios) wholestring
      nm = nm + 1
    enddo
    if (nm < 1) then
      error stop ( "No particles material found!" )
    endif
    allocate(material(1:nm), lines(1:nm), matNames(1:nm))
    call refuse_models_file(prefix)
    
    rewind(unit)
    read(unit,*)!skip first line
    !> Material lines: name, group count, then the constants as key=value
    do i = 1, nm
      read(unit,'(A)') wholestring
      p = 1
      call next_token(wholestring, p, tok)
      if (len_trim(tok) == 0 .or. len_trim(tok) > len(material(i)%matName)) then
        write(*,'(A,I0,A)') ' [ERROR] INPUT/'//trim(prefix)//'phase.txt line ', i+1, &
                            ': expected "<material> <groups> [key=value ...]", got "'//trim(wholestring)//'"'
        error stop 'IGLOO: malformed material line in the phase file'
      endif
      material(i)%matName = tok
      call next_token(wholestring, p, tok)
      !> digits only: a list-directed read of "18.015" gives 18 under ifx
      ios = 1
      if (len_trim(tok) > 0 .and. verify(trim(tok), '0123456789') == 0) read(tok,*,iostat=ios) material(i)%ngroups
      if (ios /= 0) then
        write(*,'(A,I0,A)') ' [ERROR] INPUT/'//trim(prefix)//'phase.txt line ', i+1, &
                            ': group count "'//trim(tok)//'" is not an integer'
        error stop 'IGLOO: malformed material line in the phase file'
      endif

      matNames(i) = material(i)%matName
      lines(i)    = wholestring(p:)
    enddo
    close(unit)

    !> The constants of every material, then its models and those of the constants they use
    call resolve_constants(fini, matNames, lines)
    call print_constants()
    phaseChange = .false.
    do i = 1, nm
      call select_material_models(i, material(i))
      if (material(i)%brkupSelect > 0) call read_breakup_constants(material(i)%brkupSelect, material(i)%bp, &
                                                                   material(i)%bpMethod, material(i)%bpScale)
      call apply_constants(i, material(i))
      call finalize_material_models(i, material(i))
      if (material(i)%evapSelect > 0) phaseChange = .true.
      !> The models that exclude each other, before the constants each needs
      if (material(i)%solidSelect > 0) then
        if (material(i)%evapSelect > 0) &
          error stop '[ERROR] solidification=on is exclusive with evaporation (alumina does not evaporate)'
        if (material(i)%combSelect  > 0) error stop '[ERROR] solidification=on with combustion is not supported'
      endif
      !> evaporation-interface=LK requires a vapor-fraction-driven evaporation model
      if (material(i)%intfSelect == 1 .and. material(i)%evapSelect == 1) &
        error stop '[ERROR] evaporation-interface=LK needs evaporation in {CEM,CEM-B,ASM,TC}; d2-law is BT-driven, LK inert'
      !> liquid-conduction=P2T: an evaporating material (k_l and mu_l after the table)
      if (material(i)%liqSelect > 0 .and. material(i)%evapSelect == 0) &
        error stop '[ERROR] liquid-conduction=P2T requires an evaporating material'
      !> boiling=ZGR: an evaporating material
      if (material(i)%boilSelect > 0 .and. material(i)%evapSelect == 0) &
        error stop '[ERROR] boiling=ZGR requires an evaporating material'
      if (material(i)%evapSelect > 0) then
        model = 'evaporation = '//trim(material(i)%evapWord)
        call require(i, C_TBOIL, model)
        call require(i, C_LE,    model)
        if (material(i)%intfSelect == 1) call require(i, C_ALPHAE, 'evaporation-interface = LK')
      endif
      !> Solidification: its constants, T-nuc below T-melt
      if (material(i)%solidSelect > 0) then
        call require(i, C_TMELT, 'solidification = on')
        call require(i, C_HFUS,  'solidification = on')
        call require(i, C_CPSOL, 'solidification = on')
        if (material(i)%Tnuc >= material(i)%Tmelt) error stop '[ERROR] solidification=on requires T-nuc < T-melt'
      endif
      !> Combustion: its constants, no breakup; a carried material with Beckstead alone
      if (material(i)%carryOn .and. material(i)%combSelect /= COMB_BECKSTEAD) &
        error stop 'IGLOO: carry requires combustion=Beckstead'
      select case (material(i)%combSelect)
      case (COMB_DIRECT)
        if (material(i)%brkupSelect > 0) error stop '[ERROR] combustion=direct with breakup is not supported'
        call require(i, C_QCOMB, 'combustion = direct')
        call require(i, C_TBURN, 'combustion = direct')
      case (COMB_BECKSTEAD)
        if (material(i)%brkupSelect > 0) error stop '[ERROR] combustion=Beckstead with breakup is not supported (deferred)'
        model = 'combustion = Beckstead'
        call require(i, C_QCOMB, model)
        call require(i, C_KBURN, model)
        call require(i, C_NBURN, model)
        call require(i, C_BETA,  model)
        call require(i, C_TIGN,  model)
      end select
      if (material(i)%carryOn) then
        if (material(i)%carryLaw == 0) call require(i, C_SHARE, 'carry = constant')
        call require(i, C_CARRIED, 'carry')
        call require(i, C_YIELD,   'carry')
        if (material(i)%dStop > 0._R8) &
          error stop '[ERROR] d-stop beside a carried material: it gives its own residue (residue, d-residue)'
      endif
      !> The end of the burn, either model: a residue (d-stop) that stays, or the removal at d-burnout
      if (material(i)%dStop > 0._R8 .and. material(i)%dBurn > 0._R8) &
        error stop '[ERROR] d-stop beside d-burnout: a drop that stops at its residue is never removed; give one'
    end do

    !> properties.dat: the VARIABLES line names the columns; the row scan guards what ORION does not check
    tablefile = 'INPUT/'//trim(prefix)//'properties.dat'
    inquire(file=trim(tablefile), exist=exists)
    if (.not. exists) call refuse_table(tablefile, 'no such file')
    call read_variables_line(tablefile, tokens, ntok, found)
    if (.not. found) call refuse_table(tablefile, 'no VARIABLES line')
    call classify_table_tokens(tokens(1:ntok), icp, irho, ih, ips, relative, code, ilv, imv, icpv, isig, imu, &
                               ikl, ieps)
    if (code /= TAB_OK) call refuse_table(tablefile, table_reason(code))
    !> "Enthalpy" = relative (cp*T, or the SP-database integral), "Enthalpy_abs" = formation enthalpy included
    hDatum = merge('relative', 'absolute', relative)
    call scan_rows(tablefile, ntok, nzone, nsize, ndata, nannounced, nrows, ntrail, badline)
    if (ntrail > 0) call refuse_table(tablefile, 'text after the last data row (remove it)')
    if (badline > 0) call refuse_table(tablefile, 'unreadable rows: line '//trim(itoa(badline))//' does not hold '// &
                                       trim(itoa(ntok))//' numbers')

    ios = read_points_table(orion,ntok-1,trim(tablefile))
    if (ios/=0) error stop ( "Error reading ideal-gas thermo file" )
    !> One zone per material, in phase order, all spanning the same T range (sets Tmin/Tmax).
    if (size(orion%block) /= nm) then
      write(*,'(A,I0,A,I0,A)') ' [ERROR] INPUT/'//trim(prefix)//'properties.dat has ', size(orion%block), &
                               ' zone(s) for ', nm, ' material(s) in phase.txt (one zone per material, in phase order)'
      error stop 'IGLOO: properties.dat zone count /= number of materials'
    endif
    if (nsize /= nm .or. ndata /= nm) &
      call refuse_table(tablefile, trim(itoa(nm))//' zone(s) expected (one per material), found '//trim(itoa(nzone))// &
                        ' ZONE lines, '//trim(itoa(nsize))//' I= lines and '//trim(itoa(ndata))//' blocks of rows')
    do i = 1, nm
      if (nannounced(i) /= nrows(i) .or. orion%block(i)%Ni /= nrows(i)) &
        call refuse_table(tablefile, trim(zone_label(i, material(i)%matName))//'the zone announces '// &
                          trim(itoa(orion%block(i)%Ni))//' rows but holds '//trim(itoa(nrows(i))))
    enddo
    do i = 2, nm
      if (orion%block(i)%Ni /= orion%block(1)%Ni .or. &
          nint(orion%block(i)%mesh(1,1,1,1)) /= nint(orion%block(1)%mesh(1,1,1,1))) then
        write(*,'(A,I0,A,I0,A,I0,A,I0,A,I0,A)') ' [ERROR] INPUT/'//trim(prefix)//'properties.dat zone ', i, &
          ' spans ', orion%block(i)%Ni, ' rows from T = ', nint(orion%block(i)%mesh(1,1,1,1)), &
          ' but zone 1 spans ', orion%block(1)%Ni, ' from T = ', nint(orion%block(1)%mesh(1,1,1,1)), &
          ' (every zone must cover the same temperature table)'
        error stop 'IGLOO: properties.dat zones do not share one temperature range'
      endif
    enddo
    Tmin = nint(orion%block(1)%mesh(1,1,1,1))
    Tmax = Tmin + orion%block(1)%Ni - 1
    Ni   = orion%block(1)%Ni
    allocate(colLv(Tmin:Tmax), colMv(Tmin:Tmax), colCpv(Tmin:Tmax), colPs(Tmin:Tmax))

    do i = 1, nm
      associate(blk => orion%block(i), mat => material(i))
      !> grey-body emissivity: cut to 1 above it
      mat%emissivity = constant_value(C_EMISS, i)
      if (mat%emissivity > 1._R8) then
        write(*,'(A,I0,A,ES10.3,A)') '[WARNING] IGLOO: emissivity above 1 cut to 1.0 for material ', &
                                     i, ' (given ', mat%emissivity, ')'
        mat%emissivity = 1._R8
      endif
      if (mat%emissivity > 0._R8) write(*,'(A,I0,A,ES10.3,A)') '  >> [material ', i, '] emissivity ', &
                                    mat%emissivity, ': grey-body radiation with the gas temperature'
      !> nodes on consecutive kelvins; finite positive cp and rho, h increasing and consistent with cp
      code = check_table_nodes(blk%mesh(1,1:Ni,1,1))
      if (code /= TAB_OK) call refuse_table(tablefile, trim(zone_label(i, mat%matName))//table_reason(code))
      code = check_table_columns(blk%mesh(1,1:Ni,1,1), blk%vars(icp,1:Ni,1,1), blk%vars(irho,1:Ni,1,1), &
                                 blk%vars(ih,1:Ni,1,1), relative)
      if (code /= TAB_OK) call refuse_table(tablefile, trim(zone_label(i, mat%matName))//table_reason(code))
      if (all((blk%vars(icp,2:Ni,1,1)-blk%vars(icp,1:Ni-1,1,1))==0._R8)) then
        mat%cp = blk%vars(icp,1,1,1)
      else
        mat%cpVariable = .true.
        allocate(mat%cpTab(Tmin:Tmax))
        mat%cpTab(Tmin:Tmax) = blk%vars(icp,:,1,1)
      endif
      if (all((blk%vars(irho,2:Ni,1,1)-blk%vars(irho,1:Ni-1,1,1))==0._R8)) then
        mat%rho = blk%vars(irho,1,1,1)
      else
        mat%rhoVariable = .true.
        allocate(mat%rhoTab(Tmin:Tmax))
        mat%rhoTab(Tmin:Tmax) = blk%vars(irho,:,1,1)
      endif
      !> h(T) table: the enthalpy state when cp varies; its datum (hOff) for the cp=const source term.
      allocate(mat%hTab(Tmin:Tmax))
      mat%hTab(Tmin:Tmax) = blk%vars(ih,:,1,1)
      mat%hDatum = hDatum
      if (.not. mat%cpVariable) then
        mat%hOff = mat%hTab(Tmin) - mat%cp*real(Tmin,R8)
      endif
      write(*,'(A,I0,A,ES12.4,A)') '  >> [material ', i, '] enthalpy datum '//trim(mat%hDatum)// &
                                   ' (hOff = ', mat%hOff, ' J/kg)'

      !> the surface tension and the viscosity of a breaking material: a non-zero Sigma/Viscosity column or the constant
      if (mat%brkupSelect > 0) then
        model = 'breakup = '//trim(mat%brkupWord)
        call read_positive_column(i, C_SIGMA, isig, 'Sigma', 'sigma', mat%sigTab, mat%sigVariable)
        if (.not. mat%sigVariable) then
          call require(i, C_SIGMA, model, 'Sigma')
          mat%sigma = constant_value(C_SIGMA, i)
        endif
        call read_positive_column(i, C_MULIQ, imu, 'Viscosity', 'mu', mat%mupTab, mat%mupVariable)
        if (.not. mat%mupVariable) then
          call require(i, C_MULIQ, model, 'Viscosity')
          mat%mup = constant_value(C_MULIQ, i)
        endif
      endif

      !> liquid-conduction=P2T: the conductivity and, for a material that does not break, the viscosity of the liquid
      if (mat%liqSelect > 0) then
        call read_positive_column(i, C_KLIQ, ikl, 'Conductivity', 'k-liq', mat%klTab, mat%klVariable)
        if (.not. mat%klVariable) then
          call require(i, C_KLIQ, 'liquid-conduction = P2T', 'Conductivity')
          mat%kLiq = constant_value(C_KLIQ, i)
        endif
        if (mat%brkupSelect == 0) then
          call read_positive_column(i, C_MULIQ, imu, 'Viscosity', 'mu-liq', mat%mupTab, mat%mupVariable)
          if (.not. mat%mupVariable) then
            call require(i, C_MULIQ, 'liquid-conduction = P2T', 'Viscosity')
            mat%muLiq = constant_value(C_MULIQ, i)
          endif
        endif
      elseif (ikl > 0) then
        if (any(blk%vars(ikl,1:Ni,1,1) /= 0._R8)) write(*,'(A,I0,A)') '  >> [material ', i, &
          '] Conductivity column not used: this material does not run liquid-conduction=P2T'
      endif
      if (mat%liqSelect == 0 .and. mat%brkupSelect == 0 .and. imu > 0) then
        if (any(blk%vars(imu,1:Ni,1,1) /= 0._R8)) write(*,'(A,I0,A)') '  >> [material ', i, &
          '] Viscosity column not used: this material neither breaks nor runs liquid-conduction=P2T'
      endif

      !> the grey-body emissivity eps(T): a non-zero Emissivity column or the constant; rows above 1 cut
      call read_positive_column(i, C_EMISS, ieps, 'Emissivity', 'emissivity', mat%epsTab, mat%epsVariable, &
                                ': grey-body radiation with the gas temperature')
      if (mat%epsVariable) then
        nCut = count(mat%epsTab > 1._R8)
        if (nCut > 0) then
          write(*,'(A,I0,A,I0,A,ES10.3,A)') '[WARNING] IGLOO: properties.dat Emissivity column above 1 cut to 1.0 '// &
            'for material ', i, ' (', nCut, ' rows, largest ', maxval(mat%epsTab), ')'
          where (mat%epsTab > 1._R8) mat%epsTab = 1._R8
        endif
      endif

      !> the material's vapour and Psat columns, an absent one as zeros
      colLv = 0._R8; colMv = 0._R8; colCpv = 0._R8; colPs = 0._R8
      if (ilv  > 0) colLv  = blk%vars(ilv, 1:Ni,1,1)
      if (imv  > 0) colMv  = blk%vars(imv, 1:Ni,1,1)
      if (icpv > 0) colCpv = blk%vars(icpv,1:Ni,1,1)
      if (ips  > 0) colPs  = blk%vars(ips, 1:Ni,1,1)

      !> evaporation: Lv, Mv and cpv are constants or columns of properties.dat (column_used)
      if (mat%evapSelect > 0) then
        model = 'evaporation = '//trim(mat%evapWord)
        if (.not. column_used(i, C_MV,  colMv,  'Mv'))  call require(i, C_MV,  model, 'Mv')
        if (.not. column_used(i, C_LV,  colLv,  'Lv'))  call require(i, C_LV,  model, 'Lv')
        if (.not. column_used(i, C_CPV, colCpv, 'Cpv')) then
          call require(i, C_CPV, model, 'Cpv')
          colCpv = 0._R8                      !> the constant in place of its column
        endif
        mat%Mv  = constant_value(C_MV,  i)
        mat%Lv  = constant_value(C_LV,  i)
        mat%cpv = constant_value(C_CPV, i)
        ! Pre-compute constants
        mat%LvMvOverRu = mat%Lv * mat%Mv / 8314.46_R8
        mat%invTboil   = 1._R8 / mat%Tboil
      endif
      !> direct combustion burns at T-burn; the latent heat of its transfer number is the Lv column there, else the
      !  constant
      if (mat%combSelect == COMB_DIRECT) then
        mat%Tboil = mat%Tburn
        call read_positive_column(i, C_LV, ilv, 'Lv', 'Lv', mat%LvTab, given, &
                                  ': the latent heat of combustion=direct, taken at its burning temperature')
        if (given) then
          mat%Lv = tableValue(mat%LvTab, Tmin, Tmax, mat%Tboil)
          write(*,'(A,I0,A,ES12.5,A,ES12.5,A)') '  >> [material ', i, '] combustion=direct: Lv(', mat%Tboil, &
                                                ' K) = ', mat%Lv, ' J/kg'
        else
          call require(i, C_LV, 'combustion = direct', 'Lv')
          mat%Lv = constant_value(C_LV, i)
        endif
      endif

      !> Psat column: tabulated for an evaporating material, all zero keeps Clausius-Clapeyron
      if (ips > 0) then
        if (mat%evapSelect == 0) then
          write(*,'(A,I0,A)') '  >> [material ', i, '] Psat column not used: this material does not evaporate'
        else
          code = validate_psat_column(blk%vars(ips,1:Ni,1,1), Tmin, Tmax, mat%Tboil, mat%pBoil)
          if (code == PSAT_ABSENT) then
            write(*,'(A,I0,A)') '  >> [material ', i, '] Psat column all zero: Clausius-Clapeyron is used'
          elseif (code /= PSAT_OK) then
            call refuse_table(tablefile, trim(zone_label(i, mat%matName))//'Psat column: '//psat_reason(code))
          else
            mat%psatVariable = .true.
            allocate(mat%psatTab(Tmin:Tmax))
            mat%psatTab(Tmin:Tmax) = blk%vars(ips,:,1,1)
            i0 = int(mat%Tboil)
            ratio = (mat%psatTab(i0) + (mat%psatTab(i0+1) - mat%psatTab(i0))*(mat%Tboil - real(i0,R8)))/mat%pBoil
            write(*,'(A,I0,A,I0,A,I0,A,F7.4)') '  >> [material ', i, '] p_sat tabulated from properties.dat (', &
              Tmin, '..', Tmax, ' K), psat(boiling-temperature)/boiling-pressure = ', ratio
          endif
        endif
      endif

      !> Lv, Mv, Cpv columns (the pair that gives Psat): Lv(T) and cpv(T) tabulated, Mv the column's constant
      if (ilv > 0 .or. imv > 0 .or. icpv > 0) then
        if (mat%evapSelect == 0 .and. mat%combSelect == 2) then
          if (imv > 0 .or. icpv > 0) write(*,'(A,I0,A)') '  >> [material ', i, &
            '] Mv, Cpv columns not used: combustion=direct reads the Lv column alone'
        elseif (mat%evapSelect == 0) then
          write(*,'(A,I0,A)') '  >> [material ', i, '] Lv, Mv, Cpv columns not used: this material does not evaporate'
        else
          code = validate_vapour_columns(colLv, colMv, colCpv, colPs, mat%psatVariable, Tmin, Tmax, mat%Tboil, Ru, mat%Mv)
          if (code /= VAP_OK .and. code /= VAP_ABSENT) &
            call refuse_table(tablefile, trim(zone_label(i, mat%matName))//vapour_reason(code))
          if (code == VAP_OK) then
            vapNames = ''
            if (colLv(Tmin) /= 0._R8) then
              mat%LvVariable = .true.
              allocate(mat%LvTab(Tmin:Tmax))
              mat%LvTab(Tmin:Tmax) = colLv
              mat%Lv = tableValue(mat%LvTab, Tmin, Tmax, 298.15_R8)   !> the enthalpy-datum temperature
              vapNames = trim(vapNames)//', Lv'
            endif
            if (colMv(Tmin) /= 0._R8) then
              mat%Mv = colMv(Tmin)
              vapNames = trim(vapNames)//', Mv'
            endif
            if (colCpv(Tmin) /= 0._R8) then
              mat%cpvVariable = .true.
              allocate(mat%cpvTab(Tmin:Tmax))
              mat%cpvTab(Tmin:Tmax) = colCpv
              mat%cpv = tableValue(mat%cpvTab, Tmin, Tmax, mat%Tboil)
              vapNames = trim(vapNames)//', Cpv'
            endif
            mat%LvMvOverRu = mat%Lv * mat%Mv / Ru
            if (mat%LvVariable) then
              write(*,'(A,I0,A,ES12.5,A,ES12.5,A)') '  >> [material ', i, '] vapour data tabulated from properties.dat: '// &
                trim(vapNames(3:))//' (Lv(298.15 K) = ', mat%Lv, ' J/kg, Lv(boiling-temperature) = ', &
                tableValue(mat%LvTab, Tmin, Tmax, mat%Tboil), ' J/kg)'
            else
              write(*,'(A,I0,A)') '  >> [material ', i, '] vapour data tabulated from properties.dat: '//trim(vapNames(3:))
            endif
          endif
        endif
      endif

      !> boiling-temperature given at boiling-pressure: the same Clausius-Clapeyron line anchored at one atmosphere
      if (mat%evapSelect > 0 .and. mat%pBoil /= Patm) then
        mat%invTboil = invTboil_at(mat%Tboil, mat%pBoil, mat%LvMvOverRu)
        if (.not. mat%invTboil > 0._R8) error stop &
          'IGLOO: boiling-pressure and boiling-temperature give no one-atmosphere boiling point on the Clausius-Clapeyron line'
        !> the line is the saturation curve only without a Psat column
        if (.not. mat%psatVariable) write(*,'(A,I0,A,ES12.5,A,ES12.5,A,ES12.5,A)') '  >> [material ', i, &
          '] boiling-temperature ', mat%Tboil, ' K at boiling-pressure ', mat%pBoil, &
          ' Pa: Clausius-Clapeyron through ', 1._R8/mat%invTboil, ' K at one atmosphere'
      endif

      end associate 
    enddo
    close(unit)
    call resolve_carried(material)

  contains

    !> Column icol (0: absent) of material i, positive, or the constant c in its place: the column is refused when
    !  malformed, tabulated (given) when it is used, absent when all zero.
    subroutine read_positive_column(i, c, icol, label, what, tab, given, tail)
      integer,               intent(in)    :: i, c, icol
      character(len=*),      intent(in)    :: label, what
      real(R8), allocatable, intent(inout) :: tab(:)
      logical,               intent(out)   :: given
      character(len=*),      intent(in), optional :: tail
      real(R8) :: col(Ni)
      integer  :: code
      given = .false.
      if (icol == 0) return
      col  = orion%block(i)%vars(icol,1:Ni,1,1)
      code = validate_positive_column(col)
      if (code /= COL_OK .and. code /= COL_ABSENT) &
        call refuse_table(tablefile, trim(zone_label(i, matNames(i)))//label//' column: '//column_reason(code))
      given = column_used(i, c, col, label)
      if (.not. given) return
      allocate(tab(Tmin:Tmax))
      tab(Tmin:Tmax) = col
      if (present(tail)) then
        write(*,'(A,I0,A,I0,A,I0,A)') '  >> [material ', i, '] '//what//' tabulated from properties.dat (', &
                                      Tmin, '..', Tmax, ' K)'//tail
      else
        write(*,'(A,I0,A,I0,A,I0,A)') '  >> [material ', i, '] '//what//' tabulated from properties.dat (', &
                                      Tmin, '..', Tmax, ' K)'
      endif
    end subroutine read_positive_column


    !> True when material i takes its column, false when the column is zero or input.ini gives constant c in its place
    !  (warned). Refused: a latent heat or a molar mass beside its column, which the Psat column goes with, and a
    !  constant of the phase file beside its column (ATLAS writes one or the other).
    logical function column_used(i, c, col, label)
      integer,          intent(in) :: i, c
      real(R8),         intent(in) :: col(:)
      character(len=*), intent(in) :: label
      column_used = .false.
      if (all(col == 0._R8)) return
      select case (constant_source(c, i))
      case (FROM_NONE)
        column_used = .true.
      case (FROM_PHASE)
        write(*,'(A)') ' [ERROR] '//material_label(i)//': '//constant_key(c)//' is given both on the material line '// &
          'and as the '//label//' column of properties.dat: keep one, or give it in ['//constant_section(c)// &
          '] of input.ini'
        call stop_text('IGLOO: '//constant_key(c)//' given both on the material line and as a properties.dat column')
      case (FROM_INI)
        if (c == C_LV .or. c == C_MV) then
          write(*,'(A)') ' [ERROR] '//material_label(i)//': ['//constant_section(c)//'] '//constant_key(c)// &
            ' is set and properties.dat gives the '//label//' column, which its other vapour columns go with: remove '// &
            'the key, or give - for this material'
          call stop_text('IGLOO: '//constant_key(c)//' given both in input.ini and as a properties.dat column')
        endif
        if (mpi_is_root) write(*,'(A,ES12.5,A)') '[WARNING] IGLOO: '//material_label(i)//': '//constant_key(c)// &
          ' is given by input.ini, ['//constant_section(c)//']', constant_value(c, i), ', and by the '//label// &
          ' column of properties.dat: the value of input.ini is used'
      end select
    end function column_used

  end subroutine read_cdp_properties

  !> properties.dat through ORION's structured reader, in the layout of its former points reader: per zone Ni = N rows,
  !  Nj = Nk = 1, mesh(1,1:N,1,1), vars(1:nvars,1:N,1,1). Non-zero when ORION refuses the file or a zone is not one
  !  coordinate and nvars variables at its points.
  integer function read_points_table(orion, nvars, filename) result(ios)
    use Lib_ORION_data, only: orion_data
    use Lib_Tecplot,    only: tec_read_structured_multiblock
    implicit none
    type(orion_data), intent(inout) :: orion
    integer,          intent(in)    :: nvars
    character(len=*), intent(in)    :: filename
    real(R8), allocatable :: mesh(:,:,:,:), vars(:,:,:,:)
    integer :: b, n

    ios = tec_read_structured_multiblock(orion=orion, filename=filename)
    if (ios /= 0) return
    ios = 1
    if (.not. allocated(orion%block)) return
    do b = 1, size(orion%block)
      if (.not. (allocated(orion%block(b)%mesh) .and. allocated(orion%block(b)%vars))) return
      n = size(orion%block(b)%mesh, 2)
      if (any(shape(orion%block(b)%mesh) /= [1, n, 1, 1])) return
      if (any(shape(orion%block(b)%vars) /= [nvars, n, 1, 1])) return
    enddo
    do b = 1, size(orion%block)
      n = size(orion%block(b)%mesh, 2)
      allocate(mesh(1, n, 1, 1), vars(nvars, n, 1, 1))
      mesh = reshape(orion%block(b)%mesh, [1, n, 1, 1])
      vars = reshape(orion%block(b)%vars, [nvars, n, 1, 1])
      call move_alloc(mesh, orion%block(b)%mesh)
      call move_alloc(vars, orion%block(b)%vars)
      orion%block(b)%Ni = n
      orion%block(b)%Nj = 1
      orion%block(b)%Nk = 1
    enddo
    ios = 0
  end function read_points_table


  !> The carried materials: each material that carries one ([IGLOO-Physics] carry) finds it, a 0-group line of the
  !  phase file, by name; the refusals; the carrier takes its density, heat capacity and enthalpy datum, and the
  !  stretch c of its share, yield and n-burn on the lobe table. Every 0-group line holds born parcels only.
  subroutine resolve_carried(material)
    use IGLOO_variables,      only: nm, carryColumns, trackProc, absorbs, removes
    use IGLOO_data_phases,    only: obj_material
    use IGLOO_Lib_Combustion, only: buildLobeTable, carryStretch, carryStretchX0, buildXiLaw
    use IGLOO_Mod_MPI,        only: mpi_is_root
    implicit none
    type(obj_material), intent(inout) :: material(:)
    integer :: i, j, p

    carryColumns = .false.
    !> No coupler has asked for anything yet (IGLOO_Mod_Exchange sets these)
    if (allocated(trackProc)) deallocate(trackProc)
    if (allocated(absorbs))   deallocate(absorbs)
    if (allocated(removes))   deallocate(removes)
    allocate(trackProc(nm), absorbs(nm), removes(nm))
    trackProc = .false.; absorbs = .false.; removes = .false.
    !> A line without injection groups: its parcels are born (the residues of a carrier, the births of a coupler)
    do i = 1, nm
      material(i)%bornOnly = material(i)%ngroups == 0
    enddo
    do i = 1, nm
      associate(mat => material(i))
      if (mat%carryOn) then
        p = 0
        do j = 1, nm
          if (len_trim(mat%carriedName) > 0 .and. trim(material(j)%matName) == trim(mat%carriedName)) p = j
        enddo
        if (p == 0) error stop '[ERROR] a carrying material requires carried = a 0-group material of the phase file'
        if (material(p)%ngroups /= 0) &
          error stop '[ERROR] a carrying material requires carried = a 0-group material of the phase file'
        if (material(p)%combSelect > 0 .or. material(p)%evapSelect > 0 .or. material(p)%brkupSelect > 0) &
          error stop '[ERROR] a carried material cannot burn, evaporate or break up'
        if (mat%cpVariable .or. mat%rhoVariable .or. material(p)%cpVariable .or. material(p)%rhoVariable) &
          error stop '[ERROR] a carrying material requires a constant cp and density, its own and the carried one''s'
        if (mat%hDatum /= 'absolute') &
          error stop '[ERROR] a carrying material requires the absolute enthalpy datum (an Enthalpy_abs column)'
        mat%carriedID = p
        carryColumns = .true.
        mat%rhoCar  = material(p)%rho
        mat%cpCar   = material(p)%cp
        mat%hOffCar = material(p)%hOff
        call buildLobeTable()
        if (mat%carryLaw > 0) then
          !> the law's stretch is the parcel's own, from its injected size (integrate)
          call buildXiLaw()
          mat%cStretch = 1._R8
          if (mpi_is_root) write(*,'(a,i0,a)') '  >> [material ', i, '] carries '//trim(mat%carriedName)// &
            ': carry=Gallier21 (g of the current d_Al, held at its 20 and 400 um values outside them; h held past'// &
            ' f_ox = 0.9), the stretch c per parcel'
        elseif (mat%carry0 > 0._R8) then
          mat%cStretch = carryStretchX0(mat%carryShare, mat%carryYield, mat%nBurn, mat%carry0, mat%rho, mat%rhoCar)
          write(*,'(a,i0,a,f9.6,a,f6.4)') '  >> [material ', i, '] carries '//trim(mat%carriedName)// &
                                          ': stretch c = ', mat%cStretch, ' from carried-0 = ', mat%carry0
        else
          mat%cStretch = carryStretch(mat%carryShare, mat%carryYield, mat%nBurn)
          write(*,'(a,i0,a,f9.6)') '  >> [material ', i, '] carries '//trim(mat%carriedName)// &
                                   ': stretch c = ', mat%cStretch
        endif
      endif
      if (mat%dRes > 0._R8 .and. .not. mat%resOn) error stop '[ERROR] d-residue > 0 requires residue=on'
      end associate
    enddo
    !> The log names each born-only line (root rank).
    do i = 1, nm
      if (.not. material(i)%bornOnly .or. .not. mpi_is_root) cycle
      write(*,'(a,i0,a)') '  >> [material ', i, '] '//trim(material(i)%matName)// &
                          ': 0 groups -- its parcels are born only (burnout residues, births a coupled solver adds)'
    enddo

  end subroutine resolve_carried


  !> Read bc.txt: pass 0 picks the layout -- one record per boundary face, fed to every family, or
  !  one copy of every block's table per family in ATLAS order (block, material, population);
  !  pass 1 tags every face cell from copy 1 and seeds the inflow cells (area, mdotGas); pass 2
  !  fills properties/connections, copy c into family c. The ord2 gas ghost ring is IGLOO's,
  !  filled per sweep by fillGhostRing -- never here.
  subroutine read_cdp_bc_file(name,material,geoblock,gasblock)
    use, intrinsic :: iso_fortran_env, only : R8 => real64
    use IGLOO_variables,             only: nb, nm, mesh2D, dsSwitch, dragSelect
    use IGLOO_data_block,            only: obj_block, obj_flowblock, obj_bc_cell
    use IGLOO_data_phases,           only: obj_material
    use IGLOO_RayFaceIntersection3D, only: computeArea
    use IGLOO_Lib_Statistics,        only: DiracDistr, TableDistrBase
    use IGLOO_Mod_MPI,               only: mpi_is_root, stop_text
    implicit none
    character(len=*)     , intent(in)    :: name
    type(obj_material)   , intent(in)    :: material(nm)
    type(obj_block)      , intent(inout) :: geoblock(nb)
    type(obj_flowblock)  , intent(inout) :: gasblock(nb)
    integer, parameter :: nPropDP = 10      !> inlet columns: 1-7 numbers, 8 the law, 9 ds, 10 G (401, 411)
    integer            :: b, mat, p, f, m, n, i, mend(6), nend(6)
    integer            :: u, dumi, totFam, ci_n, s, ios, nTok, readLine(9)
    integer            :: c, nCopies, nrec, nFaceTot, nfb, ic, code, hdr(5), nchi(2)
    integer, allocatable :: hdr1(:,:)   !> copy-1 headers of the current block, one column per face
    integer            :: i_g, j_g, k_g
    real(R8)           :: propBuffer(nPropDP)
    real(R8)           :: vertices(3, 8)
    character(len=256) :: tok(nPropDP)
    character(len=512) :: lineString
    integer            :: ipos, lawc, irec, nDelta
    logical            :: psdNotice
    character(len=3)   :: codeTxt     !> the record's own code (401 or 411) in a message

    totFam = 0
    do mat = 1, nm
      totFam = totFam + material(mat)%ngroups
    enddo
    psdNotice = .false.

    open(newunit=u,FILE='INPUT/'//trim(name)//'bc.txt',action='read')

    !> PASS 0: one record per boundary face (fanned out) or one copy per family (ATLAS order); else refuse.
    nFaceTot = 0
    do b = 1, size(geoblock)
      nFaceTot = nFaceTot + 2*(geoblock(b)%Ny*geoblock(b)%Nz + geoblock(b)%Nx*geoblock(b)%Nz + &
                               geoblock(b)%Nx*geoblock(b)%Ny)
    enddo
    !> A first header of 5 integers (b i j f code) is ATLAS's pure 2D layout.
    read(u,'(A)',iostat=ios) lineString
    if (ios == 0 .and. countTokens(lineString) == 5) &
      error stop 'IGLOO: bc.txt has 5 header integers (a pure 2D ATLAS file): give IGLOO the boundary &
                 &file of the one-cell-layer mesh'
    rewind(u)
    nrec = 0
    do
      read(u,*,iostat=ios) dumi, dumi, dumi, dumi, dumi, code
      if (ios < 0) exit
      !> reject codes outside {0, 100..999} (legacy single-digit bc.txt or a misaligned line)
      if (ios /= 0 .or. (code /= 0 .and. (code < 100 .or. code > 999))) then
        write(*,'(A,I0,A,I0)') ' [IGLOO::read_cdp_bc_file] bad BC cell line: record ', nrec + 1, ', bcdef = ', code
        write(*,*) '  expected 6 integer columns with a 3-digit code (or 0) in column 6.'
        write(*,*) '  Legacy-schema bc.txt? Regenerate it (ATLAS BCB) before running IGLOO.'
        error stop 'IGLOO: bc.txt line is not six integers with a 3-digit code (legacy schema?)'
      endif
      nrec = nrec + 1
      call skipPayload(u, code)
    enddo
    if (nrec == nFaceTot) then
      nCopies = 1
    elseif (totFam > 1 .and. nrec == totFam*nFaceTot) then
      nCopies = totFam
    else
      write(*,'(A,I0,A,I0,A,I0,A)') ' [IGLOO::read_cdp_bc_file] INPUT/'//trim(name)//'bc.txt holds ', nrec, &
        ' records: expected ', nFaceTot, ' (one per boundary face) or ', totFam*nFaceTot, ' (one copy per family)'
      error stop 'IGLOO: bc.txt record count is neither one copy nor one copy per family'
    endif
    rewind(u)

    !> PASS 1: tag every face cell from copy 1, allocate cell%properties for inflow cells.
    do b = 1, size(geoblock)
      blkAlloc: associate(blk => geoblock(b), gas => gasblock(b))
      mend(1:2) = blk%Ny; nend(1:2) = blk%Nz
      mend(3:4) = blk%Nx; nend(3:4) = blk%Nz
      mend(5:6) = blk%Nx; nend(5:6) = blk%Ny

      if (nCopies > 1) then
        nfb = 2*(blk%Ny*blk%Nz + blk%Nx*blk%Nz + blk%Nx*blk%Ny)
        if (allocated(hdr1)) deallocate(hdr1)
        allocate(hdr1(5, nfb))
      endif
      do c = 1, nCopies
        ic = 0
        do f = 1, 6; do n = 1, nend(f); do m = 1, mend(f)
          ic = ic + 1
          associate(cell => blk%face(f)%cell(m,n))
          read(u,*) hdr, code                       ! pass 0 validated every header
          if (c == 1) then
            if (nCopies > 1) hdr1(:, ic) = hdr
            cell%bcdef = code
            select case (cell%bcdef)
              case (101,201)
                read(u,*)
              case (102)
                call readChimera(u, cell)
              case (401:403, 411, 413)
                read(u,*)
                if (allocated(cell%properties)) deallocate(cell%properties)
                allocate(cell%properties(1:totFam, 1:nPropDP))

                ! Compute the face area, seed mdotGas from the gas.
                call blk%fmn2ijk(f, m, n, i_g, j_g, k_g)
                call blk%getVertices([i_g, j_g, k_g], vertices)
                cell%area = 0.5_R8 * (computeArea(f, vertices) + &
                                      computeArea(f + (2*mod(f,2) - 1), vertices))
                call gas%initMdotGas(cell, blk%center, i_g, j_g, k_g)
            end select
          else
            !> copy c must repeat copy 1's header integers and code
            if (any(hdr /= hdr1(:, ic)) .or. code /= cell%bcdef) then
              write(*,'(A,I0,A,I0,A,I0)') ' [IGLOO::read_cdp_bc_file] family ', c, ' of block ', b, &
                ' does not repeat the faces of family 1, at record ', ic
              error stop 'IGLOO: bc.txt family copies do not repeat the faces of copy 1'
            endif
            if (code == 102) then
              call readChimeraCounts(u, nchi)
              if (any(nchi /= cell%chimN)) then
                write(*,'(A,I0,A,I0,A,I0)') ' [IGLOO::read_cdp_bc_file] family ', c, ' of block ', b, &
                  ' does not repeat the chimera donor counts of family 1, at record ', ic
                error stop 'IGLOO: bc.txt family copies do not repeat the chimera donor counts of copy 1'
              endif
              do i = 1, sum(nchi)
                read(u,*)
              enddo
            else
              call skipPayload(u, code)
            endif
          endif
          end associate
        enddo; enddo; enddo
      enddo

      end associate blkAlloc
    enddo
    if (allocated(hdr1)) deallocate(hdr1)

    rewind(u)

    !> PASS 2: re-scan the file, populate cell%properties and connections; copy c fills family c.
    irec = 0
    do b = 1, size(geoblock)
      blkDef: associate(blk => geoblock(b), gas => gasblock(b))
      mend(1:2) = blk%Ny; nend(1:2) = blk%Nz
      mend(3:4) = blk%Nx; nend(3:4) = blk%Nz
      mend(5:6) = blk%Nx; nend(5:6) = blk%Ny

      do c = 1, nCopies; do f = 1, 6; do n = 1, nend(f); do m = 1, mend(f)
        associate(cell => blk%face(f)%cell(m,n))

        read(u,*) dumi, dumi, dumi, dumi, dumi, cell%bcdef
        irec = irec + 1

        select case (cell%bcdef)

          ! Standard / coupled connection and periodic
          case (101, 201)
            !> [block,i,j,k, face, d11..d22]; a one-layer mesh may also carry [block,i,j, face, d11..d22]
            read(u,'(A)') lineString
            nTok = countTokens(lineString)
            ci_n = 5
            if (mesh2D .and. nTok == 8) ci_n = 4
            readLine = 0
            read(lineString,*,iostat=ios) readLine(1:ci_n+4)
            if (ios /= 0 .or. nTok < ci_n+4) then
              write(*,*) ' [IGLOO::read_cdp_bc_file] connection line: ', trim(lineString)
              error stop 'IGLOO: a 101/201 connection line is not 9 integers (8 on a one-layer mesh)'
            endif
            cell%connection(1:3) = readLine(1:3)
            cell%connection(4)   = merge(1, readLine(4), mesh2D)
            cell%connectionFace  = readLine(ci_n)
            cell%orient = readLine(ci_n+1:ci_n+4)

          ! Chimera: the donors were taken in pass 1
          case (102)
            call skipPayload(u, 102)

          ! Inflows — blank/tab tokens (a slash is an ordinary character); legacy 7-column files. 411 and 413 are 401
          ! and 403 whose field 2 is the injection length delta [m] in place of kV
          case (401:403, 411, 413)
            read(u,'(A)',advance='no',iostat=ios) lineString     !> ios = 0: the line fills the buffer
            if (ios == 0) then
              write(*,'(A,I0,A)') ' [ERROR] INPUT/'//trim(name)//'bc.txt: an inlet payload line of ', &
                len(lineString), ' characters or more'
              error stop 'IGLOO: bc.txt inlet payload line too long'
            elseif (.not. is_iostat_eor(ios)) then
              write(*,'(A)') ' [ERROR] INPUT/'//trim(name)//'bc.txt: an inlet payload line cannot be read'
              error stop 'IGLOO: bc.txt inlet payload line unreadable'
            endif
            nTok = countTokens(lineString)
            if (nTok == 0) then
              write(*,*) ' [IGLOO::read_cdp_bc_file] empty property line for inflow cell'
              error stop 'IGLOO: bc.txt inlet payload line is empty'
            endif
            ipos = 1
            do s = 1, min(nTok, nPropDP)
              call next_token(lineString, ipos, tok(s))
              if (len_trim(tok(s)) >= len(tok(s))) then
                write(*,'(A,I0,A)') ' [ERROR] INPUT/'//trim(name)//'bc.txt: an inlet payload token of ', &
                  len(tok(s)), ' characters or more'
                error stop 'IGLOO: bc.txt inlet payload token too long'
              endif
            enddo
            ! Cols 1..7 numeric (6 = rp, 7 = sigmap); 'normal' direction tokens map to a sentinel.
            do s = 1, min(nTok, 7)
              propBuffer(s) = parse_dir_tok(tok(s))
            enddo
            do s = nTok + 1, 7
              propBuffer(s) = 0._R8
            enddo
            ! Col 8: a law name (sigmap <= 0 => Dirac) or a size-distribution file; absent => Dirac.
            lawc = DiracDistr
            if (nTok >= 8) lawc = law_token_code(tok(8))
            if (lawc < TableDistrBase .and. propBuffer(7) <= 0._R8) lawc = DiracDistr
            if (lawc >= TableDistrBase .and. .not. psdNotice) &
              psdNotice = psd_rp_notice(lawc - TableDistrBase, propBuffer(6), name)
            propBuffer(8) = real(lawc, R8)
            ! Col 9: per-cell injection spacing ds [m] (absent => 0 => global [IGLOO-BC] ds).
            if (nTok >= 9) then
              read(tok(9),*,iostat=ios) propBuffer(9)
              if (ios /= 0) propBuffer(9) = 0._R8
            else
              propBuffer(9) = 0._R8
            endif
            if (propBuffer(9) > 0._R8) dsSwitch = .true.
            ! Col 10 (401, 411): G, the sum of gp over the 402/403 records of the cell in the files of every dispersed
            ! phase, by which ATLAS writes krho/(1 - krho_tot) in col 1 (the mixture rule over the phases): the family
            ! injects col 1 times (mdotGas + G area). A 401 line without it is from an ATLAS before the rule (its col 1
            ! is krho): refused
            propBuffer(10) = 0._R8
            if (cell%bcdef == 401 .or. cell%bcdef == 411) then
              write(codeTxt,'(I3)') cell%bcdef
              if (nTok < 10) then
                write(*,'(A)') ' [ERROR] INPUT/'//trim(name)//'bc.txt: a '//codeTxt//' inlet line without its 10th '// &
                  'field G, the fixed mass flux of the cell: written by an ATLAS before the mixture rule over the '// &
                  'dispersed phases (its field 1 is krho); regenerate it with ATLAS BCB'
                call stop_text('IGLOO: bc.txt '//codeTxt//' line without G (an ATLAS before the mixture rule): regenerate it')
              endif
              read(tok(10),*,iostat=ios) propBuffer(10)
              if (ios /= 0) then
                write(*,'(A)') ' [ERROR] INPUT/'//trim(name)//'bc.txt: the 10th field G of a '//codeTxt//' inlet '// &
                  'line is not a number'
                call stop_text('IGLOO: bc.txt '//codeTxt//' field G unreadable')
              endif
            endif
            ! Col 2 of a 411/413 line: the injection length delta [m], a finite number > 0 (an unreadable token reads 0,
            ! a 'normal' one the direction sentinel), or refused
            if (cell%bcdef == 411 .or. cell%bcdef == 413) then
              if (.not. (propBuffer(2) > 0._R8 .and. propBuffer(2) < threshold)) then
                write(*,'(A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A)') ' [ERROR] INPUT/'//trim(name)//'bc.txt: record ', &
                  irec, ' (block ', b, ' face ', f, ' cell (', m, ',', n, '), copy ', c, '), a ', cell%bcdef, &
                  ' inlet line: its field 2, the injection length delta "'//trim(tok(2))//'", is not a finite number > 0'
                error stop 'IGLOO: bc.txt 411/413 inlet: field 2 (delta) must be a finite number > 0'
              endif
            endif
            if (nCopies == 1) then
              !> one record per face: the payload is every family's
              do i = 1, totFam
                cell%properties(i,:) = propBuffer(:)
              enddo
            else
              !> one copy per family, in ATLAS order: copy c is family c (material-major, group-minor)
              cell%properties(c,:) = propBuffer(:)
            endif

          case default

        end select

        end associate
      enddo; enddo; enddo; enddo
      end associate blkDef
    enddo
    close(u)

    !> A 401 (411) cell injects col 1, krho/(1 - krho_tot), times (mdotGas + G area), G col 10 (ATLAS): both finite and
    !> >= 0, or refuse. The 411/413 cells are counted once; their speed comes from the drag law, so NoDrag is refused.
    nDelta = 0
    do b = 1, size(geoblock)
      blkKrho: associate(blk => geoblock(b))
      mend(1:2) = blk%Ny; nend(1:2) = blk%Nz
      mend(3:4) = blk%Nx; nend(3:4) = blk%Nz
      mend(5:6) = blk%Nx; nend(5:6) = blk%Ny
      do f = 1, 6; do n = 1, nend(f); do m = 1, mend(f)
        associate(cell => blk%face(f)%cell(m,n))
        if (cell%bcdef == 411 .or. cell%bcdef == 413) nDelta = nDelta + 1
        if (cell%bcdef == 401 .or. cell%bcdef == 411) then
          ! .not. (x >= 0 .and. x <= huge): negative, NaN and infinite alike (min/minval would pass a NaN by)
          if (any(.not. (cell%properties(1:totFam, [1, 10]) >= 0._R8 .and. &
                         cell%properties(1:totFam, [1, 10]) <= huge(1._R8)))) then
            write(codeTxt,'(I3)') cell%bcdef
            write(*,'(A,I0,A,I0,A,I0,A,I0,A,ES13.6,A,ES13.6)') ' [IGLOO::read_cdp_bc_file] '//codeTxt//' inlet, block ', &
              b, ' face ', f, ' cell (', m, ',', n, '): smallest krho/(1 - krho_tot) ', &
              minval(cell%properties(1:totFam, 1)), ', smallest G ', minval(cell%properties(1:totFam, 10))
            call stop_text('IGLOO: bc.txt '//codeTxt//' inlet: krho/(1 - krho_tot) and G must be finite and >= 0')
          endif
        endif
        end associate
      enddo; enddo; enddo
      end associate blkKrho
    enddo
    if (nDelta > 0) then
      if (dragSelect == 14) then
        write(*,'(A,I0,A)') ' [ERROR] INPUT/'//trim(name)//'bc.txt: ', nDelta, ' inlet cell(s) of code 411/413, whose'// &
          ' parcels take the speed a particle reaches by drag over the injection length delta: drag = NoDrag has none'
        error stop 'IGLOO: bc.txt 411/413 inlet: the speed over delta needs a drag law (drag = NoDrag)'
      endif
      if (mpi_is_root) write(*,'(A,I0,A)') ' [IGLOO] injection length delta (codes 411/413) on ', nDelta, &
        ' inlet cells: their parcels leave at the speed ratio a particle released at rest reaches over delta by the'// &
        ' drag law, in place of kV'
    endif

    call checkChimera(geoblock)

  end subroutine read_cdp_bc_file


  !> Layer-1 donors of a 102 facelet (block, i, j, k and a volume weight per line) kept on the cell;
  !  the layer-2 lines are read and dropped.
  subroutine readChimera(u, cell)
    use IGLOO_data_block, only: obj_bc_cell
    implicit none
    integer,           intent(in)    :: u
    type(obj_bc_cell), intent(inout) :: cell
    character(len=256) :: line
    integer :: d, ios

    call readChimeraCounts(u, cell%chimN)
    if (allocated(cell%chimDonor)) deallocate(cell%chimDonor)
    if (allocated(cell%chimW))     deallocate(cell%chimW)
    if (cell%chimN(1) > 0) allocate(cell%chimDonor(cell%chimN(1), 4), cell%chimW(cell%chimN(1)))
    do d = 1, cell%chimN(1)
      read(u,'(A)') line
      read(line,*,iostat=ios) cell%chimDonor(d,:), cell%chimW(d)
      if (ios /= 0 .or. countTokens(line) /= 5) then
        write(*,*) ' [IGLOO::read_cdp_bc_file] chimera donor line: ', trim(line)
        error stop 'IGLOO: chimera donor line is not four integers and a weight'
      endif
    enddo
    do d = 1, cell%chimN(2)
      read(u,*)
    enddo
  end subroutine readChimera


  !> The counts line of a 102 record: the donor counts of the two ghost layers.
  subroutine readChimeraCounts(u, nchi)
    implicit none
    integer, intent(in)  :: u
    integer, intent(out) :: nchi(2)
    character(len=256) :: line
    integer :: ios

    read(u,'(A)',iostat=ios) line
    if (ios == 0) read(line,*,iostat=ios) nchi
    if (ios /= 0 .or. countTokens(line) /= 2) then
      write(*,*) ' [IGLOO::read_cdp_bc_file] chimera counts line: ', trim(line)
      error stop 'IGLOO: chimera donor counts line is not two non-negative integers'
    endif
    if (any(nchi < 0)) then
      write(*,*) ' [IGLOO::read_cdp_bc_file] chimera counts line: ', trim(line)
      error stop 'IGLOO: chimera donor counts line is not two non-negative integers'
    endif
  end subroutine readChimeraCounts


  !> 102 donors: interior cells of another block, layer-1 weights summing to 1 within 1e-6; prints
  !  the chimera routing line when any 102, 100 or 104 facelet exists.
  subroutine checkChimera(geoblock)
    use IGLOO_data_block, only: obj_block
    use IGLOO_Mod_MPI,    only: mpi_is_root
    implicit none
    type(obj_block), intent(in) :: geoblock(:)
    integer :: b, f, m, n, d, db, nChim, nEmpty, nUnres, nHdr

    nChim = 0; nEmpty = 0; nUnres = 0; nHdr = 0
    do b = 1, size(geoblock)
      do f = 1, 6
        do n = 1, geoblock(b)%face(f)%Nn; do m = 1, geoblock(b)%face(f)%Nm
          associate(cell => geoblock(b)%face(f)%cell(m,n))
          select case (cell%bcdef)
          case (100); nUnres = nUnres + 1
          case (104); nHdr   = nHdr + 1
          case (102)
            nChim = nChim + 1
            if (cell%chimN(1) == 0) nEmpty = nEmpty + 1
            do d = 1, cell%chimN(1)
              db = cell%chimDonor(d,1)
              if (db < 1 .or. db > size(geoblock) .or. db == b) then
                write(*,'(A,4(I0,A))') ' [IGLOO::read_cdp_bc_file] chimera donor of block ', b, ' face ', f, &
                  ' facelet (', m, ',', n, ') names another block outside the mesh or its own block'
                error stop 'IGLOO: chimera donor list names a cell outside the donor block'
              endif
              if (any(cell%chimDonor(d,2:4) < 1) .or. cell%chimDonor(d,2) > geoblock(db)%Nx .or. &
                  cell%chimDonor(d,3) > geoblock(db)%Ny .or. cell%chimDonor(d,4) > geoblock(db)%Nz) then
                write(*,'(A,4(I0,A))') ' [IGLOO::read_cdp_bc_file] chimera donor of block ', b, ' face ', f, &
                  ' facelet (', m, ',', n, ') names a cell outside its block'
                error stop 'IGLOO: chimera donor list names a cell outside the donor block'
              endif
            enddo
            if (cell%chimN(1) > 0) then
              if (abs(sum(cell%chimW) - 1._R8) > 1.e-6_R8) then
                write(*,'(A,4(I0,A),ES12.5)') ' [IGLOO::read_cdp_bc_file] chimera donors of block ', b, ' face ', f, &
                  ' facelet (', m, ',', n, '): weights sum to ', sum(cell%chimW)
                error stop 'IGLOO: chimera donor list is not normalised'
              endif
            endif
          end select
          end associate
        enddo; enddo
      enddo
    enddo
    if (mpi_is_root .and. nChim + nUnres + nHdr > 0) write(*,'(A,4(I0,A))') ' [IGLOO] chimera facelets: ', nChim, &
      ' (', nEmpty, ' with an empty donor layer, ', nUnres, ' unresolved (code 100), ', nHdr, ' header-only 104)'
  end subroutine checkChimera


  !> Read the background gas field from an ASCII Tecplot multiblock file: rank 0 parses it (the one-pass
  !  reader, ORION's reader for a file it declines or under IGLOO_TEC_FAST=0), the other ranks receive
  !  rank 0's copy.
  subroutine read_TECsolfile(filename,orion)
    use Lib_Tecplot
    use Lib_ORION_data
    use IGLOO_Mod_MPI, only: mpi_is_root, mpi_bcast_orion
    use IGLOO_Mod_TecASCII, only: tec_read_ascii_fast, tec_fast_enabled
    implicit none
    character(len=*), intent(in) :: filename
    type(orion_data) :: orion
    integer          :: error
    character(len=96) :: why

    orion%tec%node = .false.
    orion%tec%bc = .false.

    orion%tec%format = 'ascii'
    if (mpi_is_root) then
      error = 1
      if (tec_fast_enabled() .and. (index(filename,'.dat')>0 .or. index(filename,'.tec')>0)) then
        error = tec_read_ascii_fast(orion, filename, why=why)
        if (error /= 0) write(*,'(A)') ' [IGLOO] gas file read by ORION''s reader: '//trim(why)
      endif
      if (error /= 0) error = tec_read_structured_multiblock(orion=orion,filename=filename)
    endif
    call mpi_bcast_orion(orion)

  end subroutine read_TECsolfile


  !> Write the source (source.tec) and per-family eulerian (euler<fam>.tec) grid fields: the stream writer from the
  !  blocks' arrays, ORION's writer from their copies under IGLOO_TEC_FAST=0 or when the stream writer declines the
  !  blocks; `tag` is the sweep suffix appended to the file names. A file the stream writer could not write is a warning
  !  and is not written again by ORION's writer: a run-time library that loses the failure of the last write of its
  !  buffer (gfortran) would let ORION's writer put a cut file in its place.
  subroutine write_outfield(material,geoblock,sourceblock,eulerblock,srcSwitch,eulSwitch,tag)
    use IR_Precision
    use Lib_Tecplot
    use Lib_ORION_data
    use IGLOO_Mod_TecASCII, only: tec_fast_enabled
    use IGLOO_variables, only: llen, nm, nfam, IGLOO_phase_prefix, fieldSzplt, atomic_output
    use IGLOO_data_block, only: obj_block, obj_sourceblock, obj_eulerblock
    use IGLOO_data_phases, only: obj_material
    implicit none
    logical,               intent(in) :: srcSwitch, eulSwitch
    type(obj_material)   , intent(in) :: material(:)
    class(obj_block)     , intent(in) :: geoblock(:)
    type(obj_sourceblock), intent(in) :: sourceblock(:)
    type(obj_eulerblock) , intent(in) :: eulerblock(:,:)
    character(len=*), intent(in), optional :: tag
    type(orion_data)    :: orion
    integer(I4P)        :: E_IO, i, fam
    character(len=llen) :: file, varnames
    character(len=:), allocatable :: sfx, fname, fext

    sfx = ''
    if (present(tag)) sfx = tag
    fext = '.tec'
    if (fieldSzplt) fext = '.szplt'

    if (srcSwitch) then
      file = 'source'
      varnames = ''
      do i = 1, nm
        varnames = trim(varnames)//'"'//trim('wdot(')//trim(material(i)%matName)//')"'
      enddo
      varnames = trim(varnames)//trim('"Fx" "Fy" "Fz" "E"')
      write(*,*)
      write(*,*)' Writing tec-fomat file: ',trim(file),fext
      write(*,*)
      fname = 'OUTPUT/'//trim(IGLOO_phase_prefix)//trim(file)//sfx//fext
      E_IO = 1
      if (tec_fast_enabled() .and. .not. fieldSzplt) then
        E_IO = source_fast(geoblock, sourceblock, varnames, fname)
        ! "written by ORION's writer" is test_tec_write's FAIL_REGULAR_EXPRESSION: keep the text
        if (E_IO == 1) write(*,'(A)') ' [IGLOO] '//fname//' written by ORION''s writer: the stream writer declined it'
      endif
      !> 1: declined (nothing written); 2: an I/O error, not written again
      if (E_IO == 1) then
        call source_orion(geoblock, sourceblock, orion)
        if (fieldSzplt) orion%tec%format = 'binary'
        E_IO = tec_write_structured_multiblock(orion=orion,varnames=varnames,filename=fname,mode=atomic_output)
      endif
      call warn_unwritten(fname, E_IO)
    endif

    if (allocated(orion%block)) deallocate(orion%block)
    if (eulSwitch) then
      write(*,*)
      write(*,*)' Writing tec-fomat file: euler',fext,' (for each family)'
      write(*,*)
      do fam = 1, nfam
        file = 'euler'//trim(adjustl(str(.true.,fam)))
        varnames = ''
        varnames = trim(varnames)//trim('"rho<sub>p" "u<sub>p" "v<sub>p" "w<sub>p" "T<sub>p" "n<sub>p"')
        fname = 'OUTPUT/'//trim(IGLOO_phase_prefix)//trim(file)//sfx//fext
        E_IO = 1
        if (tec_fast_enabled() .and. .not. fieldSzplt) then
          E_IO = euler_fast(geoblock, eulerblock(:,fam), varnames, fname)
          ! "written by ORION's writer" is test_tec_write's FAIL_REGULAR_EXPRESSION: keep the text
          if (E_IO == 1) write(*,'(A)') ' [IGLOO] '//fname//' written by ORION''s writer: the stream writer declined it'
        endif
        !> 1: declined (nothing written); 2: an I/O error, not written again
        if (E_IO == 1) then
          call euler_orion(geoblock, eulerblock(:,fam), orion)
          if (fieldSzplt) orion%tec%format = 'binary'
          E_IO = tec_write_structured_multiblock(orion=orion,varnames=varnames,filename=fname,mode=atomic_output)
        endif
        call warn_unwritten(fname, E_IO)
      enddo
    endif

  end subroutine write_outfield


  !> The orion_data ORION's writer writes as source.tec: ASCII, cell-centred, steady (STRANDID = 0), the mesh and the
  !  source fields of every block copied.
  subroutine source_orion(geoblock, sourceblock, orion)
    use IR_Precision
    use Lib_ORION_data
    use IGLOO_variables, only: nb, nm
    use IGLOO_data_block, only: obj_block, obj_sourceblock
    implicit none
    class(obj_block)     , intent(in)    :: geoblock(:)
    type(obj_sourceblock), intent(in)    :: sourceblock(:)
    type(orion_data)     , intent(inout) :: orion
    integer(I4P) :: b, i, j, k

    orion%tec%node = .false.
    orion%tec%bc   = .false.
    orion%tec%format = 'ascii'
    ! Update for time/iter rw (to use STRANDID=0)
    orion%solutiontime = -10.d0
    allocate(orion%block(1:nb))
    do b = 1, nb
      associate(oBlock => orion%block(b))
      oBlock%name = 'Block'//trim(adjustl(str(.true.,b)))
      oBlock%Ni = geoblock(b)%Nx
      oBlock%Nj = geoblock(b)%Ny
      oBlock%Nk = geoblock(b)%Nz
      allocate(oBlock%mesh(1:3,0:geoblock(b)%Nx,0:geoblock(b)%Ny,0:geoblock(b)%Nz))
      do k = 0, geoblock(b)%Nz;  do j = 0, geoblock(b)%Ny;  do i = 0, geoblock(b)%Nx
        oBlock%mesh(1:3,i,j,k) = geoblock(b)%node(:,i,j,k)
      enddo;  enddo;  enddo
      allocate(oBlock%vars(1:nm+4,1:geoblock(b)%Nx,1:geoblock(b)%Ny,1:geoblock(b)%Nz))
      oBlock%vars(   1:nm  ,:,:,:) = sourceblock(b)%sourceMass(1:nm,:,:,:)
      oBlock%vars(nm+1:nm+3,:,:,:) = sourceblock(b)%sourceMom(1:3,:,:,:)
      oBlock%vars(   nm+4  ,:,:,:) = sourceblock(b)%sourceEn(:,:,:)
      end associate
    enddo

  end subroutine source_orion


  !> The orion_data ORION's writer writes as euler<fam>.tec for one family's blocks (eulerblock(:,fam)): as
  !  source_orion, its arrays allocated on the first call and refilled on the next.
  subroutine euler_orion(geoblock, eulerblock, orion)
    use IR_Precision
    use Lib_ORION_data
    use IGLOO_variables, only: nb
    use IGLOO_data_block, only: obj_block, obj_eulerblock
    implicit none
    class(obj_block)    , intent(in)    :: geoblock(:)
    type(obj_eulerblock), intent(in)    :: eulerblock(:)
    type(orion_data)    , intent(inout) :: orion
    integer(I4P) :: b, i, j, k

    orion%tec%node = .false.
    orion%tec%bc   = .false.
    orion%tec%format = 'ascii'
    ! Update for time/iter rw (to use STRANDID=0)
    orion%solutiontime = -10.d0
    if (.not.allocated(orion%block)) allocate(orion%block(1:nb))
    do b = 1, nb
      associate(oBlock => orion%block(b))
      oBlock%name = 'Block'//trim(adjustl(str(.true.,b)))
      oBlock%Ni = geoblock(b)%Nx
      oBlock%Nj = geoblock(b)%Ny
      oBlock%Nk = geoblock(b)%Nz
      if (.not.allocated(oBlock%mesh)) allocate(oBlock%mesh(1:3,0:geoblock(b)%Nx,0:geoblock(b)%Ny,0:geoblock(b)%Nz))
      do k = 0, geoblock(b)%Nz;  do j = 0, geoblock(b)%Ny;  do i = 0, geoblock(b)%Nx
        oBlock%mesh(1:3,i,j,k) = geoblock(b)%node(:,i,j,k)
      enddo;  enddo;  enddo
      if (.not.allocated(oBlock%vars)) allocate(oBlock%vars(1:6,1:geoblock(b)%Nx,1:geoblock(b)%Ny,1:geoblock(b)%Nz))
      oBlock%vars( 1 ,:,:,:) = eulerblock(b)%density(:,:,:)
      oBlock%vars(2:4,:,:,:) = eulerblock(b)%velocity(1:3,:,:,:)
      oBlock%vars( 5 ,:,:,:) = eulerblock(b)%temperature(:,:,:)
      oBlock%vars( 6 ,:,:,:) = eulerblock(b)%np(:,:,:)
      end associate
    enddo

  end subroutine euler_orion


  !> source.tec by the stream writer from the blocks' own arrays: 0 written, 1 a block not shaped as the solve leaves
  !  it (the caller writes its copy with ORION's writer), 2 an I/O error.
  integer function source_fast(geoblock, sourceblock, varnames, fname) result(stat)
    use, intrinsic :: iso_fortran_env, only: I8 => int64
    use IR_Precision, only: str
    use IGLOO_Mod_TecASCII, only: tec_grid_t, tec_grid_open, tec_grid_zone, tec_grid_field, tec_grid_close
    use IGLOO_variables, only: nb, nm, nsm, atomic_output
    use IGLOO_data_block, only: obj_block, obj_sourceblock
    implicit none
    class(obj_block)     , intent(in) :: geoblock(:)
    type(obj_sourceblock), intent(in) :: sourceblock(:)
    character(len=*)     , intent(in) :: varnames, fname
    type(tec_grid_t) :: g
    integer(I8) :: nmax
    integer :: b, d, m, nx, ny, nz

    stat = 1
    if (nb < 1 .or. size(geoblock) < nb .or. size(sourceblock) < nb) return
    nmax = 1
    do b = 1, nb
      nx = geoblock(b)%Nx;  ny = geoblock(b)%Ny;  nz = geoblock(b)%Nz
      if (min(nx, ny, nz) < 1) return
      if (.not. (allocated(geoblock(b)%node) .and. allocated(sourceblock(b)%sourceMass) .and. &
                 allocated(sourceblock(b)%sourceMom) .and. allocated(sourceblock(b)%sourceEn))) return
      if (any(lbound(geoblock(b)%node) /= [1, 0, 0, 0]) .or. any(ubound(geoblock(b)%node) /= [3, nx, ny, nz])) return
      if (any(lbound(sourceblock(b)%sourceMass) /= 1) .or. &
          any(ubound(sourceblock(b)%sourceMass) /= [nsm(), nx, ny, nz])) return
      if (any(lbound(sourceblock(b)%sourceMom) /= 1) .or. &
          any(ubound(sourceblock(b)%sourceMom) /= [3, nx, ny, nz])) return
      if (any(lbound(sourceblock(b)%sourceEn) /= 1) .or. any(ubound(sourceblock(b)%sourceEn) /= [nx, ny, nz])) return
      nmax = max(nmax, int(nx + 1, I8)*int(ny + 1, I8)*int(nz + 1, I8))
    enddo
    stat = tec_grid_open(g, fname, varnames, nm + 4, -10._R8, nmax, mode=atomic_output)
    if (stat /= 0) return
    do b = 1, nb
      nx = geoblock(b)%Nx;  ny = geoblock(b)%Ny;  nz = geoblock(b)%Nz
      call tec_grid_zone(g, 'Block'//trim(adjustl(str(.true.,b))), nx + 1, ny + 1, nz + 1)
      do d = 1, 3
        call tec_grid_field(g, geoblock(b)%node(d, 0:nx, 0:ny, 0:nz))
      enddo
      do m = 1, nm
        call tec_grid_field(g, sourceblock(b)%sourceMass(m, 1:nx, 1:ny, 1:nz))
      enddo
      do d = 1, 3
        call tec_grid_field(g, sourceblock(b)%sourceMom(d, 1:nx, 1:ny, 1:nz))
      enddo
      call tec_grid_field(g, sourceblock(b)%sourceEn(1:nx, 1:ny, 1:nz))
    enddo
    stat = tec_grid_close(g)
  end function source_fast


  !> euler<fam>.tec of one family's blocks (eulerblock(:,fam)) by the stream writer from their own arrays: as
  !  source_fast.
  integer function euler_fast(geoblock, eulerblock, varnames, fname) result(stat)
    use, intrinsic :: iso_fortran_env, only: I8 => int64
    use IR_Precision, only: str
    use IGLOO_Mod_TecASCII, only: tec_grid_t, tec_grid_open, tec_grid_zone, tec_grid_field, tec_grid_close
    use IGLOO_variables, only: nb, atomic_output
    use IGLOO_data_block, only: obj_block, obj_eulerblock
    implicit none
    class(obj_block)    , intent(in) :: geoblock(:)
    type(obj_eulerblock), intent(in) :: eulerblock(:)
    character(len=*)    , intent(in) :: varnames, fname
    type(tec_grid_t) :: g
    integer(I8) :: nmax
    integer :: b, d, nx, ny, nz

    stat = 1
    if (nb < 1 .or. size(geoblock) < nb .or. size(eulerblock) < nb) return
    nmax = 1
    do b = 1, nb
      nx = geoblock(b)%Nx;  ny = geoblock(b)%Ny;  nz = geoblock(b)%Nz
      if (min(nx, ny, nz) < 1) return
      if (.not. (allocated(geoblock(b)%node) .and. allocated(eulerblock(b)%density) .and. &
                 allocated(eulerblock(b)%velocity) .and. allocated(eulerblock(b)%temperature) .and. &
                 allocated(eulerblock(b)%np))) return
      if (any(lbound(geoblock(b)%node) /= [1, 0, 0, 0]) .or. any(ubound(geoblock(b)%node) /= [3, nx, ny, nz])) return
      if (any(lbound(eulerblock(b)%velocity) /= 1) .or. any(ubound(eulerblock(b)%velocity) /= [3, nx, ny, nz])) return
      if (any(lbound(eulerblock(b)%density) /= 1) .or. any(ubound(eulerblock(b)%density) /= [nx, ny, nz])) return
      if (any(lbound(eulerblock(b)%temperature) /= 1) .or. &
          any(ubound(eulerblock(b)%temperature) /= [nx, ny, nz])) return
      if (any(lbound(eulerblock(b)%np) /= 1) .or. any(ubound(eulerblock(b)%np) /= [nx, ny, nz])) return
      nmax = max(nmax, int(nx + 1, I8)*int(ny + 1, I8)*int(nz + 1, I8))
    enddo
    stat = tec_grid_open(g, fname, varnames, 6, -10._R8, nmax, mode=atomic_output)
    if (stat /= 0) return
    do b = 1, nb
      nx = geoblock(b)%Nx;  ny = geoblock(b)%Ny;  nz = geoblock(b)%Nz
      call tec_grid_zone(g, 'Block'//trim(adjustl(str(.true.,b))), nx + 1, ny + 1, nz + 1)
      do d = 1, 3
        call tec_grid_field(g, geoblock(b)%node(d, 0:nx, 0:ny, 0:nz))
      enddo
      call tec_grid_field(g, eulerblock(b)%density(1:nx, 1:ny, 1:nz))
      do d = 1, 3
        call tec_grid_field(g, eulerblock(b)%velocity(d, 1:nx, 1:ny, 1:nz))
      enddo
      call tec_grid_field(g, eulerblock(b)%temperature(1:nx, 1:ny, 1:nz))
      call tec_grid_field(g, eulerblock(b)%np(1:nx, 1:ny, 1:nz))
    enddo
    stat = tec_grid_close(g)
  end function euler_fast


  !> Write OUTPUT/<prefix>wall<tag>.tec in MOSE's wall-file layout: one zone per block face holding a wall cell
  !  (B<b>F<f>: the face's nodes, the values cell-centred), g-<mat> of every material, then g-ero and rdot. Per face
  !  cell: g-<mat> = sum(mdot)/A over the material's parcels that left through it, A the area of the cell's face,
  !  g-ero = sum(mdot*E)/A over every material's parcels (E the erosion law's ratio), rdot = g-ero/wall-density.
  subroutine write_wallfield(material, geoblock, wall, tag)
    use IR_Precision
    use Lib_Tecplot
    use Lib_ORION_data
    use IGLOO_variables,             only: nm, IGLOO_phase_prefix, fieldSzplt, atomic_output
    use IGLOO_data_block,            only: obj_block, obj_wallblock
    use IGLOO_data_phases,           only: obj_material
    use IGLOO_RayFaceIntersection3D, only: computeArea
    use IGLOO_Lib_Erosion,           only: rhoWall
    implicit none
    type(obj_material),  intent(in) :: material(:)
    class(obj_block),    intent(in) :: geoblock(:)
    type(obj_wallblock), intent(in) :: wall(:)
    character(len=*),    intent(in), optional :: tag
    type(orion_data) :: orion
    integer(I4P)     :: E_IO
    integer          :: b, f, z, m, n, i, j, k, mat, cell(3), lo(3), hi(3)
    real(R8)         :: vertices(3,8), area, ermSum
    character(len=:), allocatable :: sfx, varnames, fname

    sfx = ''
    if (present(tag)) sfx = tag
    z = 0
    do b = 1, size(wall)
      z = z + count(wall(b)%on)
    enddo
    if (z == 0) return

    orion%tec%node     = .false.
    orion%tec%bc       = .false.
    orion%tec%format   = 'ascii'
    if (fieldSzplt) orion%tec%format = 'binary'
    orion%solutiontime = -10.d0
    allocate(orion%block(1:z))
    z = 0
    do b = 1, size(wall)
      do f = 1, 6
        if (.not. wall(b)%on(f)) cycle
        z = z + 1
        associate(blk => geoblock(b), zb => orion%block(z), acc => wall(b)%face(f)%acc)
        zb%name = 'B'//trim(adjustl(str(.true.,b)))//'F'//trim(adjustl(str(.true.,f)))
        !> the face's nodes: the block's node range, the normal index on the face's plane
        lo = 0; hi = [blk%Nx, blk%Ny, blk%Nz]
        select case (f)
        case (1); hi(1) = 0
        case (2); lo(1) = blk%Nx
        case (3); hi(2) = 0
        case (4); lo(2) = blk%Ny
        case (5); hi(3) = 0
        case (6); lo(3) = blk%Nz
        end select
        allocate(zb%mesh(1:3, 0:hi(1)-lo(1), 0:hi(2)-lo(2), 0:hi(3)-lo(3)))
        zb%mesh = blk%node(:, lo(1):hi(1), lo(2):hi(2), lo(3):hi(3))
        zb%Ni = hi(1) - lo(1); zb%Nj = hi(2) - lo(2); zb%Nk = hi(3) - lo(3)
        allocate(zb%vars(1:nm+2, max(zb%Ni,1), max(zb%Nj,1), max(zb%Nk,1)))
        zb%vars = 0._R8
        do n = 1, blk%face(f)%Nn
          do m = 1, blk%face(f)%Nm
            call blk%fmn2ijk(f, m, n, i, j, k)
            call blk%getVertices([i, j, k], vertices)
            area = computeArea(f, vertices)
            !> the cell's place in the zone: the face-local (m,n), 1 across the face
            select case (f)
            case (1,2);   cell = [1, m, n]
            case (3,4);   cell = [m, 1, n]
            case default; cell = [m, n, 1]
            end select
            ermSum = 0._R8
            do mat = 1, nm
              zb%vars(mat, cell(1), cell(2), cell(3)) = acc(2,mat,m,n)/area
              ermSum = ermSum + acc(1,mat,m,n)
            enddo
            zb%vars(nm+1, cell(1), cell(2), cell(3)) = ermSum/area
            zb%vars(nm+2, cell(1), cell(2), cell(3)) = ermSum/(area*rhoWall)
          enddo
        enddo
        end associate
      enddo
    enddo

    varnames = ''
    do mat = 1, nm
      varnames = varnames//'"g-'//trim(material(mat)%matName)//'"'
    enddo
    varnames = varnames//'"g-ero""rdot"'
    write(*,*)
    write(*,*)' Writing tec-format file: wall',trim(merge('.szplt', '.tec  ', fieldSzplt))
    write(*,*)
    fname = 'OUTPUT/'//trim(IGLOO_phase_prefix)//'wall'//sfx//trim(merge('.szplt', '.tec  ', fieldSzplt))
    E_IO = tec_write_structured_multiblock(orion=orion,varnames=varnames,filename=fname,mode=atomic_output)
    call warn_unwritten(fname, E_IO)

  end subroutine write_wallfield


  !> Merge the last solve's per-rank particle-output shards into the serial file layout, from the shards' block indices
  !  (pidx(stream, material), gathered on the root rank), and delete them (root only; no-op at one rank). A file whose
  !  shards were not all written is not merged: a warning, the previous file kept.
  subroutine merge_rank_particle_files(material, pidx, tag)
    use, intrinsic :: iso_fortran_env, only: I8 => int64
    use IGLOO_variables,   only: IGLOO_phase_prefix, trajOn, scatOn, snapOn, planeOn, injOn, partBin, timeAccurate
    use IGLOO_data_phases, only: obj_material
    use IGLOO_Mod_MPI,     only: mpi_size_, block_mode
    use IGLOO_records,     only: partIndex, STR_TRAJ, STR_EXIT, STR_PLANE, STR_SNAP, STR_SCAT, STR_INJ
    implicit none
    type(obj_material), intent(in) :: material(:)
    type(partIndex),    intent(in) :: pidx(:,:)
    character(len=*), intent(in), optional :: tag
    character(len=:), allocatable :: sfx, stem
    character(len=4) :: ext
    integer :: m
    integer(I8), allocatable :: nSh

    if (mpi_size_ <= 1) return
    !> a steady block-mode run counts the items that share a parcel key (a changing gas); unallocated: absent, a stop
    if (block_mode() .and. .not. timeAccurate) allocate(nSh, source=0_I8)

    sfx = ''
    if (present(tag)) sfx = trim(tag)
    ext = merge('.bin', '.dat', partBin)

    do m = 1, size(material)
      stem = 'OUTPUT/'//trim(IGLOO_phase_prefix)
      !> block mode: the shards are in slot order (an arrival's rows follow the rank's pinned parcels'): sorted merge
      if (block_mode()) then
        if (trajOn) call merge_sorted_stream(stem//'trajectories-'//trim(material(m)%matName)//sfx, pidx(STR_TRAJ, m), &
                                             ext, .false., nSh)
        call merge_sorted_stream(stem//'outloc-'//trim(material(m)%matName)//sfx, pidx(STR_EXIT, m), ext, .false., nSh)
        if (scatOn) call merge_sorted_stream(stem//'scatter-'//trim(material(m)%matName)//sfx, pidx(STR_SCAT, m), &
                                             ext, .false., nSh)
        if (snapOn) call merge_sorted_stream(stem//'snapshot-'//trim(material(m)%matName)//sfx, pidx(STR_SNAP, m), &
                                             ext, .false., nSh)
        if (planeOn) call merge_sorted_stream(stem//'planes-'//trim(material(m)%matName)//sfx, pidx(STR_PLANE, m), &
                                              ext, .false., nSh)
        if (injOn) call merge_sorted_stream(stem//'injection-'//trim(material(m)%matName)//sfx, pidx(STR_INJ, m), &
                                            ext, .false., nSh)
        cycle
      endif
      !> same streams and switches as the opens in solve
      if (trajOn) call merge_or_warn(stem//'trajectories-'//trim(material(m)%matName)//sfx, pidx(STR_TRAJ, m))
      call merge_or_warn(stem//'outloc-'//trim(material(m)%matName)//sfx, pidx(STR_EXIT, m))
      if (scatOn) call merge_or_warn(stem//'scatter-'//trim(material(m)%matName)//sfx, pidx(STR_SCAT, m))
      if (snapOn) call merge_or_warn(stem//'snapshot-'//trim(material(m)%matName)//sfx, pidx(STR_SNAP, m))
      if (planeOn) call merge_or_warn(stem//'planes-'//trim(material(m)%matName)//sfx, pidx(STR_PLANE, m))
      if (injOn) call merge_or_warn(stem//'injection-'//trim(material(m)%matName)//sfx, pidx(STR_INJ, m))
    enddo
    if (allocated(nSh)) write(*,'(A,I0)') ' [IGLOO] block mode: particle-file items sharing a parcel key: ', nSh

  contains

    subroutine merge_or_warn(base, idx)
      character(len=*), intent(in) :: base
      type(partIndex),  intent(in) :: idx
      if (idx%status == 0) then
        call merge_one_stream(base, idx, ext)
      else
        call warn_unwritten(base//ext, idx%status)
      endif
    end subroutine merge_or_warn

  end subroutine merge_rank_particle_files


  !> The root rank's warning on an output that was not written: the run goes on, the previous file is kept.
  subroutine warn_unwritten(fname, status)
    character(len=*), intent(in) :: fname
    integer,          intent(in) :: status
    if (status == 0) return
    write(*,'(A,I0,A)') ' [WARNING] '//fname//' was not written (status ', status, ')'
  end subroutine warn_unwritten


  !> Merge `<base>.rank0<ext>` ... `<base>.rank<N-1><ext>` into `<base><ext>` (.dat, .bin) in (group, key) order, the order of the
  !  one-rank file: a k-way merge over the shards' indices, each shard read once in its own order. A line every shard
  !  holds (group 0 or key 0: the `variables=` line, the zone lines) is written once, from rank 0, and checked against
  !  every shard; a parcel block (key = its ID) comes from the one rank that integrated it. Each index must tile its
  !  shard and ascend in (group, key). The merged file is written under the temporary name of Lib_AtomicFile and
  !  renamed when whole; the shards are deleted then. A write that fails is a warning: the previous file stays, and so
  !  do the shards, the sweep's only copy of the records.
  subroutine merge_one_stream(base, idx, ext)
    use, intrinsic :: iso_fortran_env, only: I8 => int64
    use IGLOO_Mod_MPI, only: mpi_size_, mpi_abort_all
    use IGLOO_records, only: partIndex
    use IGLOO_variables, only: atomic_output
    use Lib_AtomicFile, only: atomic_part_name, atomic_commit, atomic_abort
    use IGLOO_Mod_FileClose, only: close_output
    implicit none
    character(len=*), intent(in) :: base
    character(len=*), intent(in) :: ext
    type(partIndex),  intent(in) :: idx
    integer, allocatable :: u(:), head(:), last(:)
    integer(I8), allocatable :: next(:), pg(:), pk(:)
    character(len=:), allocatable :: blk, ref, part
    integer(I8) :: g, k, gb, kb, sz
    integer :: r, b, uo, ios, j, wios

    allocate(u(0:mpi_size_-1), head(0:mpi_size_-1), last(0:mpi_size_-1), next(0:mpi_size_-1), &
             pg(0:mpi_size_-1), pk(0:mpi_size_-1))
    !> rank r's items: head(r)..last(r), item j at idx%rows(4*j-3:4*j)
    last(0) = idx%cnt(0)/4
    head(0) = 1
    do r = 1, mpi_size_-1
      head(r) = last(r-1) + 1
      last(r) = last(r-1) + idx%cnt(r)/4
    enddo
    next = 1; pg = -1; pk = -1
    do r = 0, mpi_size_-1
      !> opened without action='read' so the unit can later be closed with status='delete'
      open(newunit=u(r), file=shard_name(base,r,ext), access='stream', form='unformatted', status='old', iostat=ios)
      if (ios /= 0) call mpi_abort_all('rank-file merge: cannot open shard '//shard_name(base,r,ext))
      inquire(unit=u(r), size=sz)
      if (sz /= sum(idx%rows(4*head(r):4*last(r):4))) &
        call mpi_abort_all('rank-file merge: the index does not tile the shard '//shard_name(base,r,ext))
    enddo
    part = atomic_part_name(base//ext, atomic_output)
    open(newunit=uo, file=part, access='stream', form='unformatted', status='replace', &
         action='write', iostat=wios)
    if (wios /= 0) then
      call atomic_abort(part, base//ext)
      call warn_unwritten(base//ext, wios)
      do r = 0, mpi_size_-1
        close(u(r))
      enddo
      return
    endif

    do
      !> the smallest (group, key) at the ranks' heads; rank 0 first on a tie
      b = -1
      do r = 0, mpi_size_-1
        if (head(r) > last(r)) cycle
        j = head(r)
        g = idx%rows(4*j-3); k = idx%rows(4*j-2)
        if (b < 0) then
          b = r; gb = g; kb = k
        elseif (g < gb .or. (g == gb .and. k < kb)) then
          b = r; gb = g; kb = k
        endif
      enddo
      if (b < 0) exit
      call take(b, ref)
      if (wios == 0) write(uo, iostat=wios) ref
      if (gb == 0 .or. kb == 0) then
        !> a line every shard holds: the same bytes at every rank's head
        do r = 0, mpi_size_-1
          if (r == b) cycle
          j = head(r)
          if (j > last(r)) call mpi_abort_all('rank-file merge: shards disagree on a header line, '//base)
          if (idx%rows(4*j-3) /= gb .or. idx%rows(4*j-2) /= kb) &
            call mpi_abort_all('rank-file merge: shards disagree on a header line, '//base)
          call take(r, blk)
          if (len(blk) /= len(ref) .or. blk /= ref) &
            call mpi_abort_all('rank-file merge: shards disagree on a header line, '//base)
        enddo
      else
        !> a parcel block: no other rank holds this parcel
        do r = 0, mpi_size_-1
          if (r == b .or. head(r) > last(r)) cycle
          j = head(r)
          if (idx%rows(4*j-3) == gb .and. idx%rows(4*j-2) == kb) &
            call mpi_abort_all('rank-file merge: one parcel''s block in two shards, '//base)
        enddo
      endif
    enddo

    ios = close_output(uo, part)
    if (wios == 0) wios = ios
    if (wios == 0) wios = atomic_commit(part, base//ext, atomic_output)
    if (wios /= 0) then
      call atomic_abort(part, base//ext)
      call warn_unwritten(base//ext, wios)
    endif
    do r = 0, mpi_size_-1
      if (wios == 0) then
        close(u(r), status='delete')
      else
        close(u(r))
      endif
    enddo

  contains

    !> Read rank r's head item into blk and advance; the item must start where the previous one ended and follow it
    !  in (group, key).
    subroutine take(r, blk)
      integer, intent(in) :: r
      character(len=:), allocatable, intent(out) :: blk
      integer :: j, ios
      integer(I8) :: g, k
      j = head(r)
      g = idx%rows(4*j-3); k = idx%rows(4*j-2)
      if (idx%rows(4*j-1) /= next(r)) &
        call mpi_abort_all('rank-file merge: the index does not tile the shard '//shard_name(base,r,ext))
      if (g < pg(r) .or. (g == pg(r) .and. k <= pk(r))) &
        call mpi_abort_all('rank-file merge: a shard out of (group, ID) order, '//shard_name(base,r,ext))
      pg(r) = g; pk(r) = k
      allocate(character(len=idx%rows(4*j)) :: blk)
      read(u(r), pos=idx%rows(4*j-1), iostat=ios) blk
      if (ios /= 0) call mpi_abort_all('rank-file merge: block read failed, '//shard_name(base,r,ext))
      next(r) = next(r) + idx%rows(4*j)
      head(r) = j + 1
    end subroutine take

  end subroutine merge_one_stream


  !> Block mode: merge `<base>.rank0<ext>` ... into `<base><ext>` from the shards' indices (idx, gathered on the root)
  !  in (group, key) order, the one-rank file's. A line every shard holds (group 0 or key 0) is written once, from rank
  !  0, in rank 0's order, and must be the same bytes in every shard; a parcel's item comes from one shard. A shard
  !  need not ascend (block mode writes in slot order). append: the parcel items go after an existing `<base><ext>`,
  !  no header line, in place (a record of the steps, appended to by design). Otherwise `<base><ext>` is written under
  !  the temporary name of Lib_AtomicFile ([IGLOO-IO] atomic-output; false: in place) and renamed when whole. shared:
  !  two parcel items of one key are both written, by rank then slot, and counted in it; absent, they stop the run.
  !  Root only; the shards are deleted then. A shard that was not written (idx%status, every rank's shard removed at
  !  ps_close) or a write that fails is one warning: the previous file stays, but a file written in place (append, or
  !  mode false) as the failure left it, and so do the shards of a failed write. status, when present: 0 written, else
  !  that failure's status; touched, when present: the failure came after the open of `<base><ext>` in place.
  subroutine merge_sorted_stream(base, idx, ext, append, shared, status, touched)
    use, intrinsic :: iso_fortran_env, only: I8 => int64
    use IGLOO_Mod_MPI, only: mpi_size_, mpi_abort_all
    use IGLOO_records, only: partIndex, SEG_RADIX
    use IGLOO_variables, only: atomic_output
    use Lib_AtomicFile, only: atomic_part_name, atomic_commit, atomic_abort
    use IGLOO_Mod_FileClose, only: close_output
    implicit none
    character(len=*), intent(in) :: base, ext
    type(partIndex),  intent(in) :: idx
    logical,          intent(in) :: append
    integer(I8),      intent(inout), optional :: shared
    integer, optional, intent(out) :: status
    logical, optional, intent(out) :: touched
    integer, allocatable :: u(:), head(:), last(:), it(:), ord(:), wk(:)
    integer(I8), allocatable :: key(:,:)
    character(len=:), allocatable :: blk, ref, part
    integer(I8) :: sz, pos, g, k
    integer :: r, j, n, n0, uo, ios, i, j0, wios

    if (present(touched)) touched = .false.
    if (present(status)) status = idx%status
    if (idx%status /= 0) then
      call warn_unwritten(base//ext, idx%status)
      return
    endif
    allocate(u(0:mpi_size_-1), head(0:mpi_size_-1), last(0:mpi_size_-1))
    last(0) = idx%cnt(0)/4
    head(0) = 1
    do r = 1, mpi_size_-1
      head(r) = last(r-1) + 1
      last(r) = last(r-1) + idx%cnt(r)/4
    enddo
    !> each index tiles its shard in index order
    do r = 0, mpi_size_-1
      open(newunit=u(r), file=shard_name(base,r,ext), access='stream', form='unformatted', status='old', iostat=ios)
      if (ios /= 0) call mpi_abort_all('rank-file merge: cannot open shard '//shard_name(base,r,ext))
      inquire(unit=u(r), size=sz)
      pos = 1
      do j = head(r), last(r)
        if (idx%rows(4*j-1) /= pos) call mpi_abort_all('rank-file merge: the index does not tile the shard '// &
                                                        shard_name(base,r,ext))
        pos = pos + idx%rows(4*j)
      enddo
      if (pos - 1 /= sz) call mpi_abort_all('rank-file merge: the index does not tile the shard '//shard_name(base,r,ext))
    enddo
    !> the header lines: every shard holds rank 0's, in its order
    do r = 1, mpi_size_-1
      j0 = head(0)
      do j = head(r), last(r)
        if (idx%rows(4*j-3) /= 0 .and. idx%rows(4*j-2) /= 0) cycle
        do while (j0 <= last(0))
          if (idx%rows(4*j0-3) == 0 .or. idx%rows(4*j0-2) == 0) exit
          j0 = j0 + 1
        enddo
        if (j0 > last(0)) call mpi_abort_all('rank-file merge: shards disagree on a header line, '//base)
        call readItem(0, j0, ref); call readItem(r, j, blk)
        if (idx%rows(4*j-3) /= idx%rows(4*j0-3) .or. idx%rows(4*j-2) /= idx%rows(4*j0-2) .or. blk /= ref .or. &
            len(blk) /= len(ref)) call mpi_abort_all('rank-file merge: shards disagree on a header line, '//base)
        j0 = j0 + 1
      enddo
      do while (j0 <= last(0))
        if (idx%rows(4*j0-3) == 0 .or. idx%rows(4*j0-2) == 0) &
          call mpi_abort_all('rank-file merge: shards disagree on a header line, '//base)
        j0 = j0 + 1
      enddo
    enddo
    !> the items to write: rank 0's header lines (unless append), every shard's parcel items; sort keys
    n = last(mpi_size_-1)
    allocate(it(n), key(3, n))
    n0 = 0
    do r = 0, mpi_size_-1
      do j = head(r), last(r)
        g = idx%rows(4*j-3); k = idx%rows(4*j-2)
        if (g == 0 .or. k == 0) then
          if (r /= 0 .or. append) cycle
        endif
        n0 = n0 + 1
        it(n0) = j
        !> a parcel item's word: group + SEG_RADIX*segment (steady block mode; a header line's is its group)
        if (g == 0 .or. k == 0) then
          key(:, n0) = [g, k, 0_I8]
        else
          key(:, n0) = [mod(g, int(SEG_RADIX, I8)), k, g/SEG_RADIX]
        endif
      enddo
    enddo
    !> stable merge sort of 1..n0 by key; equal keys: a header line keeps rank 0's order, two parcel items theirs
    !  (rank, then the shard's slot order), counted in shared, or a stop without it
    allocate(ord(n0), wk(n0))
    ord = [(i, i = 1, n0)]
    call sortItems(1, n0)
    do i = 2, n0
      if (all(key(:, ord(i)) == key(:, ord(i-1))) .and. key(1, ord(i)) /= 0 .and. key(2, ord(i)) /= 0) then
        if (.not. present(shared)) call mpi_abort_all('rank-file merge: one parcel''s block in two shards, '//base)
        if (present(shared)) shared = shared + 1_I8
      endif
    enddo
    if (append) then
      part = base//ext
      open(newunit=uo, file=part, access='stream', form='unformatted', status='old', position='append', &
           action='write', iostat=wios)
    else
      part = atomic_part_name(base//ext, atomic_output)
      open(newunit=uo, file=part, access='stream', form='unformatted', status='replace', action='write', &
           iostat=wios)
    endif
    if (present(status)) status = wios
    if (wios /= 0) then
      call atomic_abort(part, base//ext)
      call warn_unwritten(base//ext, wios)
      do r = 0, mpi_size_-1
        close(u(r))
      enddo
      return
    endif
    do i = 1, n0
      j = it(ord(i))
      do r = 0, mpi_size_-1
        if (j >= head(r) .and. j <= last(r)) exit
      enddo
      call readItem(r, j, blk)
      write(uo, iostat=wios) blk
      if (wios /= 0) exit
    enddo
    ios = close_output(uo, part)
    if (wios == 0) wios = ios
    if (wios == 0 .and. .not. append) wios = atomic_commit(part, base//ext, atomic_output)
    if (present(status)) status = wios
    if (wios /= 0) then
      !> a file written in place (append, or mode false) stays as the failure left it
      call atomic_abort(part, base//ext)
      call warn_unwritten(base//ext, wios)
      if (present(touched)) touched = part == base//ext
    endif
    do r = 0, mpi_size_-1
      if (wios == 0) then
        close(u(r), status='delete')
      else
        close(u(r))
      endif
    enddo

  contains

    !> Item j of rank r's shard.
    subroutine readItem(r, j, b)
      integer, intent(in) :: r, j
      character(len=:), allocatable, intent(out) :: b
      integer :: ios
      allocate(character(len=idx%rows(4*j)) :: b)
      if (idx%rows(4*j) == 0) return
      read(u(r), pos=idx%rows(4*j-1), iostat=ios) b
      if (ios /= 0) call mpi_abort_all('rank-file merge: block read failed, '//shard_name(base,r,ext))
    end subroutine readItem

    !> key(:, a) before key(:, b) (lexicographic)
    logical function before(a, b)
      integer, intent(in) :: a, b
      integer :: c
      before = .false.
      do c = 1, 3
        if (key(c, a) < key(c, b)) then
          before = .true.; return
        elseif (key(c, a) > key(c, b)) then
          return
        endif
      enddo
    end function before

    !> Stable top-down merge sort of ord(lo:hi).
    recursive subroutine sortItems(lo, hi)
      integer, intent(in) :: lo, hi
      integer :: mid, a, b, c
      if (hi <= lo) return
      mid = (lo + hi)/2
      call sortItems(lo, mid); call sortItems(mid+1, hi)
      a = lo; b = mid + 1; c = lo
      do while (a <= mid .and. b <= hi)
        if (before(ord(b), ord(a))) then
          wk(c) = ord(b); b = b + 1
        else
          wk(c) = ord(a); a = a + 1
        endif
        c = c + 1
      enddo
      do while (a <= mid); wk(c) = ord(a); a = a + 1; c = c + 1; enddo
      do while (b <= hi);  wk(c) = ord(b); b = b + 1; c = c + 1; enddo
      ord(lo:hi) = wk(lo:hi)
    end subroutine sortItems

  end subroutine merge_sorted_stream


  !> Per-rank shard file name `<base>.rank<r><ext>`.
  function shard_name(base, r, ext) result(fn)
    implicit none
    character(len=*), intent(in)  :: base, ext
    integer,          intent(in)  :: r
    character(len=:), allocatable :: fn
    character(len=16) :: buf

    write(buf,'(A,I0)') '.rank', r
    fn = base//trim(buf)//ext
  end function shard_name


  !> Skip the payload of a bc.txt record whose header carries `code`: one line for a 101/201
  !  connection or a 401-403/411/413 inlet; the counts line and the donor lines of a 102 chimera facelet.
  subroutine skipPayload(u, code)
    implicit none
    integer, intent(in) :: u, code
    integer :: nchi(2), d
    select case (code)
    case (101, 201, 401:403, 411, 413); read(u,*)
    case (102)
      call readChimeraCounts(u, nchi)
      do d = 1, sum(nchi)
        read(u,*)
      enddo
    end select
  end subroutine skipPayload


  !> Convert an input token to a real; a token containing 'normal' returns the face-normal sentinel.
  pure function parse_dir_tok(tok) result(val)
    implicit none
    character(len=*), intent(in) :: tok
    real(R8) :: val
    integer  :: ios_loc
    character(len=len(tok)) :: tok_
    tok_ = adjustl(tok)
    if (index(trim(tok_), 'normal') > 0) then
      val = 10._R8 * threshold
    else
      read(tok_, *, iostat=ios_loc) val
      if (ios_loc /= 0) val = 0.0_R8
    endif
  end function parse_dir_tok


  !> Number of whitespace-separated tokens in a string.
  pure function countTokens(s) result(n)
    implicit none
    character(len=*), intent(in) :: s
    integer :: n, i, slen
    logical :: in_tok
    character, parameter :: tab = char(9)
    slen = len_trim(s)
    n = 0
    in_tok = .false.
    do i = 1, slen
      if (s(i:i) /= ' ' .and. s(i:i) /= tab) then
        if (.not. in_tok) then
          n = n + 1
          in_tok = .true.
        endif
      else
        in_tok = .false.
      endif
    enddo
  end function countTokens


  !> Next blank/tab-delimited token of str from position p (advanced past it); '' at the end.
  subroutine next_token(str, p, tok)
    implicit none
    character(len=*), intent(in)    :: str
    integer,          intent(inout) :: p
    character(len=*), intent(out)   :: tok
    integer :: q, n

    n = len_trim(str)
    tok = ''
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
    tok = str(p:q-1)
    p = q
  end subroutine next_token


  !> bc.txt column 8 -> law code: a law name, else a size-distribution file found as written or as
  !  INPUT/<basename> (TableDistrBase + its registry index); a token naming no file is refused, as a
  !  missing file when it holds '.' or '/', as an unsupported law otherwise.
  function law_token_code(tok) result(code)
    use IGLOO_Lib_Statistics, only: lawCode, isLawName, isPSDFile, loadPSDTable, TableDistrBase
    implicit none
    character(len=*), intent(in) :: tok
    integer :: code
    if (isLawName(tok)) then
      code = lawCode(tok)
    elseif (isPSDFile(tok) .or. scan(trim(tok), './') > 0) then
      code = TableDistrBase + loadPSDTable(tok)
    else
      write(*,'(A)') ' [ERROR] [IGLOO::read_cdp_bc_file] unsupported distribution law: '//trim(tok)
      write(*,'(A)') '         expected Dirac, Normal, LogNormal, RosinRammler or the path of a size-distribution file'
      error stop 'IGLOO: unsupported distribution law'
    endif
  end function law_token_code


  !> True when the column-6 radius rp > 0 lies outside table idx (a table ignores it); the root rank says so.
  logical function psd_rp_notice(idx, rp, name) result(noticed)
    use IGLOO_Lib_Statistics, only: psdTab
    use IGLOO_Mod_MPI,        only: mpi_is_root
    implicit none
    integer,          intent(in) :: idx
    real(R8),         intent(in) :: rp
    character(len=*), intent(in) :: name
    associate(t => psdTab(idx))
    noticed = rp > 0._R8 .and. (2._R8*rp < t%edge(0) .or. 2._R8*rp > t%edge(t%K))
    if (noticed .and. mpi_is_root) write(*,'(A)') ' [NOTICE] INPUT/'//trim(name)//'bc.txt: the radius in column 6'// &
                                                  ' lies outside '//t%file//', which sets the size (columns 6 and 7 are ignored)'
    end associate
  end function psd_rp_notice


  !> Refuses INPUT/<prefix>properties.dat: the reason and the expected header, then the stop.
  subroutine refuse_table(file, reason)
    use, intrinsic :: iso_fortran_env, only: error_unit
    use IGLOO_Lib_Properties, only: grammar
    character(len=*), intent(in) :: file, reason
    write(*,'(A)') ' [ERROR] '//trim(file)//': '//reason
    write(*,'(A)') '         '//grammar
    write(error_unit,'(A)') 'IGLOO: '//trim(file)//': '//reason
    error stop
  end subroutine refuse_table


  !> Refusals name the zone when there are several materials.
  function zone_label(i, name) result(txt)
    use IGLOO_variables, only: nm
    integer,          intent(in) :: i
    character(len=*), intent(in) :: name
    character(len=96) :: txt
    txt = ''
    if (nm > 1) txt = 'zone '//trim(itoa(i))//' ('//trim(name)//'): '
  end function zone_label


  pure function itoa(i) result(txt)
    integer, intent(in) :: i
    character(len=16) :: txt
    write(txt, '(I0)') i
  end function itoa


end module IGLOO_IO
