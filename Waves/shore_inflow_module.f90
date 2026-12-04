! Injection of the avalanche along the shoreline of the lake (mode 'shore').
! Method and original module (internal_inflow_module): C. Gotelli, AVAC-QGIS.
!
! The file shore_inflow.data is written by create_shore_inflow (module_waves.py). For each
! shoreline cell, it gives the discharge Q of snow entering the lake and the momentum
! fluxes Q*u and Q*v as functions of time. The rates are multiplied by damping
! (snow density / water density) when the file is read.
module shore_inflow_module

    implicit none
    save

    integer :: ntimes = 0
    integer :: ncells = 0
    real(kind=8), allocatable :: shore_times(:), shore_x(:), shore_y(:)
    real(kind=8), allocatable :: shore_rates(:,:,:)   ! (3, time, cell)

contains

    subroutine read_shore_inflow(fname, damping)
        character(len=*), intent(in) :: fname
        real(kind=8), intent(in) :: damping
        integer :: unit, icell, io

        unit = 73
        open(unit, file=trim(fname), status="old", action="read", iostat=io)
        if (io /= 0) then
            print *, "*** Missing file: ", trim(fname), ". Run Waves_preprocess first."
            stop 1
        end if
        read(unit,*) ntimes, ncells
        allocate(shore_times(ntimes), shore_x(ncells), shore_y(ncells), shore_rates(3,ntimes,ncells))
        read(unit,*) shore_times
        do icell = 1, ncells
            read(unit,*) shore_x(icell), shore_y(icell)
            read(unit,*) shore_rates(:,:,icell)
        end do
        close(unit)
        shore_rates = damping*shore_rates
        print *, "Number of shoreline cells: ", ncells

    end subroutine read_shore_inflow


    subroutine apply_shore_inflow(meqn, mbc, mx, my, xlower, ylower, dx, dy, q, t, dt)
        integer, intent(in) :: meqn, mbc, mx, my
        real(kind=8), intent(in) :: xlower, ylower, dx, dy, t, dt
        real(kind=8), intent(inout) :: q(meqn,1-mbc:mx+mbc,1-mbc:my+mbc)
        integer :: it, icell, i, j
        real(kind=8) :: tm, w, rate(3)

        if (ncells == 0) return
        tm = t + 0.5d0*dt
        if (tm < shore_times(1) .or. tm > shore_times(ntimes)) return
        it = min(count(shore_times <= tm), ntimes-1)
        w  = (tm - shore_times(it))/(shore_times(it+1) - shore_times(it))

        do icell = 1, ncells
            i = floor((shore_x(icell) - xlower)/dx) + 1
            j = floor((shore_y(icell) - ylower)/dy) + 1
            if (i < 1 .or. i > mx .or. j < 1 .or. j > my) cycle
            rate = (1.d0-w)*shore_rates(:,it,icell) + w*shore_rates(:,it+1,icell)
            q(1:3,i,j) = q(1:3,i,j) + dt*rate/(dx*dy)
        end do

    end subroutine apply_shore_inflow

end module shore_inflow_module
