subroutine setprob
    use waves_utilities
    use shore_inflow_module, only: read_shore_inflow
    implicit none
    save

    call read_data()
    if (trim(inflow_mode) == "shore") then
        call read_shore_inflow(trim(BC_dir) // "/shore_inflow.data", damping)
        allocate(q_avac(1,4,1,5), times(1))   ! not used, but bc2amr needs their size
        q_avac = 0.d0
        times  = 0.d0
    else if (trim(inflow_mode) == "bc") then
        call init_bc()
    else
        print *, "*** Unknown mode: ", trim(inflow_mode), ". Use 'shore' or 'bc'."
        stop 1
    end if

end subroutine setprob
