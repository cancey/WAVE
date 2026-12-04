! Parameters of WAVE, and avalanche data prescribed at the boundaries of the domain (mode 'bc')
! Original module: A. Giboulot (TriftGeoClaw)
module waves_utilities
    implicit none
    save

    real(kind=8), allocatable :: q_avac(:,:,:,:)   ! time, side, point, (x, y, h, hu, hv)
    real(kind=8), allocatable :: times(:)
    real(kind=8) :: damping          ! snow density / water density
    real(kind=8) :: lake_alt
    logical :: conserve_inflow       ! impose the discharge of the avalanche at the boundary
    character(len=255) :: inflow_mode, BC_dir

contains

    SUBROUTINE read_data()

        INTEGER :: i, unit=2

        call opendatafile(unit, "setprob.data")
            READ(unit,*) inflow_mode
            READ(unit,*) damping
            READ(unit,*) lake_alt
            READ(unit,*) BC_dir
            READ(unit,*) conserve_inflow
        CLOSE(unit)


    END SUBROUTINE read_data


    subroutine read_times()
        character(len=255) :: fname, path
        integer :: io, n, i
        integer :: unit

        unit = 2
        path = trim(BC_dir) // "/"
        fname = trim(path) // "times.txt"
        print "(A,A)", "Reading ", trim(fname)
        open(unit, file=fname)
            n = 0
            do 
                read(unit,*,iostat=io)
                if (io /= 0) then
                    exit
                end if
                n = n + 1
            end do
            allocate(times(n))
        rewind(unit)
            do i = 1, n
                read(unit,*) times(i)
            end do
        close(unit)
    end subroutine read_times


    subroutine init_bc()

        character(len=6), dimension(4) :: sides
        character(len=255) :: ftemp
        character(len=255) :: fname, path
        real(kind=8) :: x, y, h, hu, hv
        integer :: unit, io, i, n, mthbc
        integer :: num_cells
    
        unit = 2
        sides = [character(len=6) :: "left", "right", "bottom", "top"]

        call read_times()
 
        num_cells = 0
        do mthbc = 1, 4
            do i = 1, size(times)
                n = 0
                write(fname,"(A,I0.4, A4)") trim(sides(mthbc))//"_",i-1,".npy"
                path  = trim(BC_dir) // "/"
				fname = trim(path) // fname
                open(unit, file=fname, status="old")
                    do
                        read(unit,*,iostat=io)
                        if (io /= 0) then
                            exit
                        end if
                        n = n + 1
                    end do
                close(unit)
                num_cells = max(num_cells, n)
            end do
        end do
 
        allocate(q_avac(size(times), 4, num_cells, 5))
        print "(A,I10)", "size(q_avac)    = ", size(q_avac)
        print "(A,I10)", "size(q_avac, 1) = ", size(q_avac, 1)
        print "(A,I10)", "size(q_avac, 2) = ", size(q_avac, 2)
        print "(A,I10)", "size(q_avac, 3) = ", size(q_avac, 3)
        print "(A,I10)", "size(q_avac, 4) = ", size(q_avac, 4)
   
        do mthbc = 1, 4
            do i = 1, size(times)
                write(fname,"(A,I0.4, A4)") trim(sides(mthbc))//"_",i-1,".npy"
                fname = trim(path) // fname
                open(unit, file=fname, status="old")
                do n = 1, num_cells
                    read(unit,*, iostat=io) x, y, h, hu, hv
                    q_avac(i, mthbc, n, 1) = x
                    q_avac(i, mthbc, n, 2) = y
                    q_avac(i, mthbc, n, 3) = h
                    q_avac(i, mthbc, n, 4) = hu
                    q_avac(i, mthbc, n, 5) = hv
                end do
                close(unit)
            end do
        end do
    end subroutine init_bc


    INTEGER FUNCTION closest_inf(value, array)

        REAL(KIND=8), DIMENSION(:), INTENT(IN) :: array
        REAL(KIND=8), INTENT(IN) :: value

        IF (ALL(value<array)) THEN
            closest_inf = MINLOC(array, DIM=1)
        ELSE
            closest_inf = MINLOC(ABS(array-value), MASK=array<=value, DIM=1)
        END IF

    END FUNCTION closest_inf


    INTEGER FUNCTION closest_sup(value, array)

        REAL(kind=8), dimension(:), INTENT(IN) :: array
        REAL(kind=8), INTENT(IN) :: value

        IF (ALL(array<=value)) THEN
            closest_sup = MAXLOC(array, DIM=1)
        ELSE
            closest_sup = MINLOC(ABS(array-value), mask=array>value, DIM=1)
        END IF

    END FUNCTION closest_sup


    FUNCTION interp1d4d(t, ts, q)

        REAL(kind=8), INTENT(IN) :: t, ts(:), q(:,:,:,:)
        REAL(kind=8), & 
        dimension(SIZE(q,2),SIZE(q,3),SIZE(q,4)) :: interp1d4d
        INTEGER :: i, s

        i = closest_inf(t, ts)
        s = closest_sup(t, ts)
        IF (ts(s)<t) THEN
            interp1d4d = q(i,:,:,:)*0
        ELSE IF (t<ts(i)) THEN
            interp1d4d = q(s,:,:,:)*0
        ELSE IF (i == s) THEN   ! t is exactly the last time: no interval to interpolate
            interp1d4d = q(i,:,:,:)
        ELSE
            interp1d4d = q(i,:,:,:) + &
                        (q(s,:,:,:) - q(i,:,:,:)) * &
                        (t - ts(i)) / (ts(s) - ts(i))
        END IF

    END FUNCTION interp1d4d


    FUNCTION interp1d2d(xnew, x, q)

        REAL(kind=8), INTENT(IN) :: xnew, x(:), q(:,:)
        REAL(kind=8), dimension(SIZE(q,2)) :: interp1d2d
        INTEGER :: i, s

        i = closest_inf(xnew, x)
        s = closest_sup(xnew, x)
        IF (.not.(x(i)<=xnew.and.xnew<=x(s))) THEN
            IF (xnew>=MINVAL(x) .and. MAXVAL(x)>=xnew) THEN
                PRINT *, "####", MINVAL(x), x(i), xnew, x(s), MAXVAL(x)
                stop
            END IF
        END IF
        IF (x(i)==x(s)) THEN
            interp1d2d = q(i,:)
        ELSE
            interp1d2d = q(i,:) + &
                        (q(s,:) - q(i,:)) * &
                        (MAX(x(i),MIN(x(s),xnew)) - x(i)) / &
                        (x(s) - x(i))
        END IF

    END FUNCTION interp1d2d


    FUNCTION inflow_state(q, inormal, inward)
        ! State to be set in the ghost cells so that the discharge entering the domain
        ! is that of the avalanche.
        ! A slow and thick flow (subcritical, Fr < 1) would otherwise behave like a wall of
        ! water at the boundary: it collapses into the domain, with a discharge much larger than
        ! that of the avalanche. The depth is thus limited to the critical depth (q**2/g)**(1/3).
        ! Fast flows (Fr >= 1) are not modified.
        !   * q       : h, hu, hv (water equivalent, i.e. after damping)
        !   * inormal : component normal to the boundary (2 for hu, 3 for hv)
        !   * inward  : +1 if the flow enters with a positive velocity (left, bottom), -1 otherwise
        use geoclaw_module, only: grav

        REAL(KIND=8), INTENT(IN) :: q(3)
        INTEGER, INTENT(IN) :: inormal, inward
        REAL(KIND=8) :: inflow_state(3), qn, hc
        INTEGER :: itang

        inflow_state = q
        IF (.not. conserve_inflow) RETURN
        qn = inward*q(inormal)
        IF (qn <= 0.d0 .or. q(1) <= 0.d0) THEN   ! nothing enters here: free outflow
            inflow_state = 0.d0
            RETURN
        END IF
        hc = (qn**2/grav)**(1.d0/3.d0)
        IF (q(1) > hc) THEN
            itang = 5 - inormal
            inflow_state(1)     = hc
            inflow_state(itang) = q(itang)*hc/q(1)   ! same tangential velocity
        END IF

    END FUNCTION inflow_state

end module waves_utilities
