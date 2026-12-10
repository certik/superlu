!> Translation of SRC/mc64ad.c (HSL MC64A/AD maximum weighted matching).
!>
!> COPYRIGHT (c) 1999  Council for the Central Laboratory of the
!> Research Councils.    All rights reserved.
!> PACKAGE MC64A/AD
!> AUTHORS Iain Duff (i.duff@rl.ac.uk) and Jacko Koster (jak@ii.uib.no)
!> LAST UPDATE 20/09/99
!>
!> Defines the 11 external bind(C) functions from SRC/mc64ad.c:
!>   mc64id_, mc64ad_, mc64bd_, mc64dd_, mc64ed_, mc64fd_,
!>   mc64rd_, mc64sd_, mc64qd_, mc64ud_, mc64wd_.
!> All arrays use 1-based indexing (matching the original Fortran 77 code).

!> Initialize default control parameters ICNTL(1:10) for MC64A/AD.
function mc64id_(icntl) bind(C, name="mc64id_") result(ret)
    use superlu_kinds, only: int_t
    implicit none
    integer(int_t) :: icntl(*)
    integer(int_t) :: ret
    integer(int_t) :: i

    icntl(1) = 6_int_t
    icntl(2) = 6_int_t
    icntl(3) = -1_int_t
    do i = 4_int_t, 10_int_t
        icntl(i) = 0_int_t
    end do
    ret = 0_int_t
end function mc64id_

!> Find a column permutation (and optional scaling) for an N x N sparse matrix
!> so that the permuted matrix has large entries on its diagonal.
function mc64ad_(job, n, ne, ip, irn, a, num, cperm, liw, iw, ldw, dw, &
                 icntl, info) bind(C, name="mc64ad_") result(ret)
    use iso_c_binding, only: c_int
    use superlu_kinds, only: dp, int_t
    use superlu_api, only: dmach, mc64bd_, mc64rd_, mc64sd_, mc64wd_
    use superlu_libc, only: slu_print, c_string, NL
    use superlu_fmt, only: fmt_d, fmt_f
    implicit none
    integer(int_t) :: job, n, ne, num, liw, ldw
    integer(int_t) :: ip(*), irn(*), iw(*), icntl(*), info(*)
    integer(c_int) :: cperm(*)
    real(dp) :: a(*), dw(*)
    integer(int_t) :: ret

    integer(int_t) :: i, j, k, idum
    real(dp) :: fact, rinf

    rinf = dmach(c_string("Overflow"))

    ! Check value of JOB
    if (job < 1_int_t .or. job > 5_int_t) then
        info(1) = -1_int_t
        info(2) = job
        if (icntl(1) >= 0_int_t) then
            call slu_print(" ****** Error in MC64A/AD. INFO(1) = " // &
                           fmt_d(int(info(1), c_int), 2) // &
                           " because JOB = " // fmt_d(int(job, c_int)) // NL)
        end if
        ret = 0_int_t
        return
    end if

    ! Check value of N
    if (n < 1_int_t) then
        info(1) = -2_int_t
        info(2) = n
        if (icntl(1) >= 0_int_t) then
            ! NOTE(port): C prints *job instead of *n here.
            call slu_print(" ****** Error in MC64A/AD. INFO(1) = " // &
                           fmt_d(int(info(1), c_int), 2) // &
                           " because N = " // fmt_d(int(job, c_int)) // NL)
        end if
        ret = 0_int_t
        return
    end if

    ! Check value of NE
    if (ne < 1_int_t) then
        info(1) = -3_int_t
        info(2) = ne
        if (icntl(1) >= 0_int_t) then
            ! NOTE(port): C prints *job instead of *ne here.
            call slu_print(" ****** Error in MC64A/AD. INFO(1) = " // &
                           fmt_d(int(info(1), c_int), 2) // &
                           " because NE = " // fmt_d(int(job, c_int)) // NL)
        end if
        ret = 0_int_t
        return
    end if

    ! Check LIW
    if (job == 1_int_t) k = n * 5_int_t
    if (job == 2_int_t) k = n * 4_int_t
    if (job == 3_int_t) k = n * 10_int_t + ne
    if (job == 4_int_t) k = n * 5_int_t
    if (job == 5_int_t) k = n * 5_int_t
    if (liw < k) then
        info(1) = -4_int_t
        info(2) = k
        if (icntl(1) >= 0_int_t) then
            call slu_print(" ****** Error in MC64A/AD. INFO(1) = " // &
                           fmt_d(int(info(1), c_int), 2) // &
                           " LIW too small, must be at least " // &
                           fmt_d(int(k, c_int), 8) // NL)
        end if
        ret = 0_int_t
        return
    end if

    ! Check LDW (not checked if JOB = 1)
    if (job > 1_int_t) then
        if (job == 2_int_t) k = n
        if (job == 3_int_t) k = ne
        if (job == 4_int_t) k = n * 2_int_t + ne
        if (job == 5_int_t) k = n * 3_int_t + ne
        if (ldw < k) then
            info(1) = -5_int_t
            info(2) = k
            if (icntl(1) >= 0_int_t) then
                call slu_print(" ****** Error in MC64A/AD. INFO(1) = " // &
                               fmt_d(int(info(1), c_int), 2) // &
                               " LDW too small, must be at least " // &
                               fmt_d(int(k, c_int), 8) // NL)
            end if
            ret = 0_int_t
            return
        end if
    end if

    if (icntl(4) == 0_int_t) then
        ! Check row indices. Use IW(1:N) as workspace.
        do i = 1_int_t, n
            iw(i) = 0_int_t
        end do
        do j = 1_int_t, n
            do k = ip(j), ip(j + 1_int_t) - 1_int_t
                i = irn(k)
                ! Check for row indices that are out of range
                if (i < 1_int_t .or. i > n) then
                    info(1) = -6_int_t
                    info(2) = j
                    if (icntl(1) >= 0_int_t) then
                        call slu_print(" ****** Error in MC64A/AD. INFO(1) = " // &
                                       fmt_d(int(info(1), c_int), 2) // &
                                       " Column " // fmt_d(int(j, c_int), 8) // &
                                       " contains an entry with invalid row index " // &
                                       fmt_d(int(i, c_int), 8) // NL)
                    end if
                    ret = 0_int_t
                    return
                end if
                ! Check for repeated row indices within a column
                if (iw(i) == j) then
                    info(1) = -7_int_t
                    info(2) = j
                    if (icntl(1) >= 0_int_t) then
                        call slu_print(" ****** Error in MC64A/AD. INFO(1) = " // &
                                       fmt_d(int(info(1), c_int), 2) // &
                                       "        Column " // fmt_d(int(j, c_int), 8) // &
                                       " contains two or more entries with row index " // &
                                       fmt_d(int(i, c_int), 8) // NL)
                    end if
                    ret = 0_int_t
                    return
                else
                    iw(i) = j
                end if
            end do
        end do
    end if

    ! Print diagnostics on input
    if (icntl(3) >= 0_int_t) then
        call slu_print("  ****** Input parameters for MC64A/AD: JOB = " // &
                       fmt_d(int(job, c_int), 8) // ", N = " // &
                       fmt_d(int(n, c_int)) // ", NE = " // &
                       fmt_d(int(ne, c_int), 8) // NL)
        call slu_print(" IP(1:N+1)   = ")
        do j = 1_int_t, n + 1_int_t
            call slu_print(fmt_d(int(ip(j), c_int), 8))
            if (mod(j, 8_int_t) == 0_int_t) call slu_print(NL)
        end do
        call slu_print(NL // " IRN(1:NE) = ")
        do j = 1_int_t, ne
            call slu_print(fmt_d(int(irn(j), c_int), 8))
            if (mod(j, 8_int_t) == 0_int_t) call slu_print(NL)
        end do
        call slu_print(NL)
        if (job > 1_int_t) then
            call slu_print(" A(1:NE)     = ")
            do j = 1_int_t, ne
                ! NOTE(port): C format string is "%f14.4" (literally %f + "14.4").
                call slu_print(fmt_f(a(j)) // "14.4")
                if (mod(j, 4_int_t) == 0_int_t) call slu_print(NL)
            end do
            call slu_print(NL)
        end if
    end if

    ! Set components of INFO to zero
    do i = 1_int_t, 10_int_t
        info(i) = 0_int_t
    end do

    if (job == 1_int_t) then
        ! Compute maximum matching with MC21A/AD (disabled in SuperLU)
        do j = 1_int_t, n
            iw(j) = ip(j + 1_int_t) - ip(j)
        end do
        call slu_print(" ****** Warning from MC64A/AD. Need to link mc21ad." // NL)
        ! NOTE(port): In C, mc21ad_ is #if 0'd out so *num is left uninitialized
        ! (UB when checked at `num < n` below, crashing dldperm if garbage < n).
        ! Setting num = n avoids UB and matches the C reference (info(1) = 0).
        num = n
    else if (job == 2_int_t) then
        ! Compute bottleneck matching; IW(1:4N), DW(1:N) are workspaces
        idum = mc64bd_(n, ne, ip(1), irn(1), a(1), cperm(1), num, &
                       iw(1), iw(n + 1_int_t), iw(2_int_t * n + 1_int_t), &
                       iw(3_int_t * n + 1_int_t), dw(1))
    else if (job == 3_int_t) then
        ! Compute bottleneck matching; copy IRN into IW, ABS(A) into DW
        do k = 1_int_t, ne
            iw(k) = irn(k)
            dw(k) = abs(a(k))
        end do
        ! Sort entries in each column by decreasing value
        idum = mc64rd_(n, ne, ip(1), iw(1), dw(1))
        ! IW(NE+1:NE+10N) is workspace
        idum = mc64sd_(n, ne, ip(1), iw(1), dw(1), cperm(1), num, &
                       iw(ne + 1_int_t), iw(ne + n + 1_int_t), &
                       iw(ne + 2_int_t * n + 1_int_t), iw(ne + 3_int_t * n + 1_int_t), &
                       iw(ne + 4_int_t * n + 1_int_t), iw(ne + 5_int_t * n + 1_int_t), &
                       iw(ne + 6_int_t * n + 1_int_t))
    else if (job == 4_int_t) then
        do j = 1_int_t, n
            fact = 0.0_dp
            do k = ip(j), ip(j + 1_int_t) - 1_int_t
                if (abs(a(k)) > fact) fact = abs(a(k))
            end do
            do k = ip(j), ip(j + 1_int_t) - 1_int_t
                dw(2_int_t * n + k) = fact - abs(a(k))
            end do
        end do
        ! B = DW(2N+1:2N+NE); IW(1:5N) and DW(1:2N) are workspaces
        idum = mc64wd_(n, ne, ip(1), irn(1), dw(2_int_t * n + 1_int_t), &
                       cperm(1), num, iw(1), iw(n + 1_int_t), &
                       iw(2_int_t * n + 1_int_t), iw(3_int_t * n + 1_int_t), &
                       iw(4_int_t * n + 1_int_t), dw(1), dw(n + 1_int_t))
    else if (job == 5_int_t) then
        do j = 1_int_t, n
            fact = 0.0_dp
            do k = ip(j), ip(j + 1_int_t) - 1_int_t
                dw(3_int_t * n + k) = abs(a(k))
                if (dw(3_int_t * n + k) > fact) fact = dw(3_int_t * n + k)
            end do
            dw(2_int_t * n + j) = fact
            if (fact /= 0.0_dp) then
                fact = log(fact)
            else
                fact = rinf / real(n, dp)
            end if
            do k = ip(j), ip(j + 1_int_t) - 1_int_t
                if (dw(3_int_t * n + k) /= 0.0_dp) then
                    dw(3_int_t * n + k) = fact - log(dw(3_int_t * n + k))
                else
                    dw(3_int_t * n + k) = rinf / real(n, dp)
                end if
            end do
        end do
        ! B = DW(3N+1:3N+NE); IW(1:5N) and DW(1:2N) are workspaces
        idum = mc64wd_(n, ne, ip(1), irn(1), dw(3_int_t * n + 1_int_t), &
                       cperm(1), num, iw(1), iw(n + 1_int_t), &
                       iw(2_int_t * n + 1_int_t), iw(3_int_t * n + 1_int_t), &
                       iw(4_int_t * n + 1_int_t), dw(1), dw(n + 1_int_t))
        if (num == n) then
            do j = 1_int_t, n
                if (dw(2_int_t * n + j) /= 0.0_dp) then
                    dw(n + j) = dw(n + j) - log(dw(2_int_t * n + j))
                else
                    dw(n + j) = 0.0_dp
                end if
            end do
        end if
        ! Check size of scaling factors
        fact = log(rinf) * 0.5_dp
        do j = 1_int_t, n
            if (.not. (dw(j) < fact .and. dw(n + j) < fact)) then
                info(1) = 2_int_t
                exit
            end if
        end do
    end if

    if (info(1) == 0_int_t .and. num < n) then
        ! Matrix is structurally singular, return with warning
        info(1) = 1_int_t
        if (icntl(2) >= 0_int_t) then
            call slu_print(" ****** Warning from MC64A/AD. INFO(1) = " // &
                           fmt_d(int(info(1), c_int), 2) // &
                           " The matrix is structurally singular." // NL)
        end if
    end if
    if (info(1) == 2_int_t) then
        ! Scaling factors are large, return with warning
        if (icntl(2) >= 0_int_t) then
            call slu_print(" ****** Warning from MC64A/AD. INFO(1) = " // &
                           fmt_d(int(info(1), c_int), 2) // NL // &
                           "        Some scaling factors may be too large." // NL)
        end if
    end if

    ! Print diagnostics on output
    if (icntl(3) >= 0_int_t) then
        call slu_print(" ****** Output parameters for MC64A/AD: INFO(1:2)  = " // &
                       fmt_d(int(info(1), c_int), 8) // &
                       fmt_d(int(info(2), c_int), 8) // NL)
        call slu_print(" NUM        = " // fmt_d(int(num, c_int), 8))
        call slu_print(" CPERM(1:N) = ")
        do j = 1_int_t, n
            call slu_print(fmt_d(cperm(j), 8))
            if (mod(j, 8_int_t) == 0_int_t) call slu_print(NL)
        end do
        if (job == 5_int_t) then
            call slu_print(NL // " DW(1:N)    = ")
            do j = 1_int_t, n
                call slu_print(fmt_f(dw(j), 3, 11))
                if (mod(j, 5_int_t) == 0_int_t) call slu_print(NL)
            end do
            call slu_print(NL // " DW(N+1:2N) = ")
            do j = 1_int_t, n
                call slu_print(fmt_f(dw(n + j), 3, 11))
                if (mod(j, 5_int_t) == 0_int_t) call slu_print(NL)
            end do
            call slu_print(NL)
        end if
    end if

    ret = 0_int_t
end function mc64ad_

!> Bottleneck matching (JOB = 2): maximize the smallest diagonal entry using
!> Dijkstra-like shortest augmenting path searches.
function mc64bd_(n, ne, ip, irn, a, iperm, num, jperm, pr, q, l, d) &
    bind(C, name="mc64bd_") result(ret)
    use iso_c_binding, only: c_int
    use superlu_kinds, only: dp, int_t
    use superlu_api, only: dmach, mc64dd_, mc64ed_, mc64fd_
    use superlu_libc, only: c_string
    implicit none
    integer(int_t) :: n, ne, num
    integer(int_t) :: ip(*), irn(*), jperm(*), pr(*), q(*), l(*)
    integer(c_int) :: iperm(*)
    real(dp) :: a(*), d(*)
    integer(int_t) :: ret

    integer(int_t) :: c1, i, j, k, i0, q0, ii, jj, kk, up, kk1, kk2
    integer(int_t) :: isp, jsp, low, jord, qlen, idum, jdum, ret_sub
    real(dp) :: a0, ai, di, bv, dq0, csp, dnew, rinf

    c1 = 1_int_t
    rinf = dmach(c_string("Overflow"))

    ! Initialization
    num = 0_int_t
    bv = rinf
    do k = 1_int_t, n
        iperm(k) = 0_c_int
        jperm(k) = 0_int_t
        pr(k) = ip(k)
        d(k) = 0.0_dp
    end do

    ! Scan columns of matrix
    do j = 1_int_t, n
        a0 = -1.0_dp
        do k = ip(j), ip(j + 1_int_t) - 1_int_t
            i = irn(k)
            ai = abs(a(k))
            if (ai > d(i)) d(i) = ai
            if (jperm(j) /= 0_int_t) cycle
            if (ai >= bv) then
                a0 = bv
                if (iperm(i) /= 0_c_int) cycle
                jperm(j) = i
                iperm(i) = int(j, c_int)
                num = num + 1_int_t
            else
                if (ai <= a0) cycle
                a0 = ai
                i0 = i
            end if
        end do
        if (a0 /= -1.0_dp .and. a0 < bv) then
            bv = a0
            if (iperm(i0) /= 0_c_int) cycle
            iperm(i0) = int(j, c_int)
            jperm(j) = i0
            num = num + 1_int_t
        end if
    end do

    ! Update BV with smallest of all the largest maximum absolute values of rows
    do i = 1_int_t, n
        bv = min(bv, d(i))
    end do
    if (num == n) then
        ret = 0_int_t
        return
    end if

    ! Rescan unassigned columns; improve initial assignment
    do j = 1_int_t, n
        if (jperm(j) /= 0_int_t) cycle
        do k = ip(j), ip(j + 1_int_t) - 1_int_t
            i = irn(k)
            ai = abs(a(k))
            if (ai < bv) cycle
            if (iperm(i) == 0_c_int) go to 90
            jj = int(iperm(i), int_t)
            kk1 = pr(jj)
            kk2 = ip(jj + 1_int_t) - 1_int_t
            if (kk1 > kk2) cycle
            do kk = kk1, kk2
                ii = irn(kk)
                if (iperm(ii) /= 0_c_int) cycle
                if (abs(a(kk)) >= bv) go to 80
            end do
            pr(jj) = kk2 + 1_int_t
        end do
        cycle
80      jperm(jj) = ii
        iperm(ii) = int(jj, c_int)
        pr(jj) = kk + 1_int_t
90      num = num + 1_int_t
        jperm(j) = i
        iperm(i) = int(j, c_int)
        pr(j) = k + 1_int_t
    end do
    if (num == n) then
        ret = 0_int_t
        return
    end if

    ! Prepare for main loop
    do i = 1_int_t, n
        d(i) = -1.0_dp
        l(i) = 0_int_t
    end do

    ! Main loop: Dijkstra-like shortest augmenting path search
    do jord = 1_int_t, n
        if (jperm(jord) /= 0_int_t) cycle
        qlen = 0_int_t
        low = n + 1_int_t
        up = n + 1_int_t
        csp = -1.0_dp
        j = jord
        pr(j) = -1_int_t

        ! Scan column J
        do k = ip(j), ip(j + 1_int_t) - 1_int_t
            i = irn(k)
            dnew = abs(a(k))
            if (csp >= dnew) cycle
            if (iperm(i) == 0_c_int) then
                csp = dnew
                isp = i
                jsp = j
                if (csp >= bv) go to 160
            else
                d(i) = dnew
                if (dnew >= bv) then
                    low = low - 1_int_t
                    q(low) = i
                else
                    qlen = qlen + 1_int_t
                    l(i) = qlen
                    ret_sub = mc64dd_(i, n, q(1), d(1), l(1), c1)
                end if
                jj = int(iperm(i), int_t)
                pr(jj) = j
            end if
        end do

        do jdum = 1_int_t, num
            ! If Q2 is empty, extract new rows from Q
            if (low == up) then
                if (qlen == 0_int_t) go to 160
                i = q(1)
                if (csp >= d(i)) go to 160
                bv = d(i)
                do idum = 1_int_t, n
                    ret_sub = mc64ed_(qlen, n, q(1), d(1), l(1), c1)
                    l(i) = 0_int_t
                    low = low - 1_int_t
                    q(low) = i
                    if (qlen == 0_int_t) exit
                    i = q(1)
                    if (d(i) /= bv) exit
                end do
            end if
            ! Move row Q0
            up = up - 1_int_t
            q0 = q(up)
            dq0 = d(q0)
            l(q0) = up
            ! Scan column that matches with row Q0
            j = int(iperm(q0), int_t)
            do k = ip(j), ip(j + 1_int_t) - 1_int_t
                i = irn(k)
                if (l(i) >= up) cycle
                dnew = min(dq0, abs(a(k)))
                if (csp >= dnew) cycle
                if (iperm(i) == 0_c_int) then
                    csp = dnew
                    isp = i
                    jsp = j
                    if (csp >= bv) go to 160
                else
                    di = d(i)
                    if (di >= bv .or. di >= dnew) cycle
                    d(i) = dnew
                    if (dnew >= bv) then
                        if (di /= -1.0_dp) then
                            ret_sub = mc64fd_(l(i), qlen, n, q(1), d(1), l(1), c1)
                        end if
                        l(i) = 0_int_t
                        low = low - 1_int_t
                        q(low) = i
                    else
                        if (di == -1.0_dp) then
                            qlen = qlen + 1_int_t
                            l(i) = qlen
                        end if
                        ret_sub = mc64dd_(i, n, q(1), d(1), l(1), c1)
                    end if
                    jj = int(iperm(i), int_t)
                    pr(jj) = j
                end if
            end do
        end do

160     if (csp /= -1.0_dp) then
            ! Update bottleneck value and trace augmenting path backward in PR
            bv = min(bv, csp)
            num = num + 1_int_t
            i = isp
            j = jsp
            do jdum = 1_int_t, num + 1_int_t
                i0 = jperm(j)
                jperm(j) = i
                iperm(i) = int(j, c_int)
                j = pr(j)
                if (j == -1_int_t) exit
                i = i0
            end do
        end if

        do kk = up, n
            i = q(kk)
            d(i) = -1.0_dp
            l(i) = 0_int_t
        end do
        do kk = low, up - 1_int_t
            i = q(kk)
            d(i) = -1.0_dp
        end do
        do kk = 1_int_t, qlen
            i = q(kk)
            d(i) = -1.0_dp
            l(i) = 0_int_t
        end do
    end do

    if (num == n) then
        ret = 0_int_t
        return
    end if

    ! Matrix is structurally singular, complete IPERM (JPERM, PR are work arrays)
    do j = 1_int_t, n
        jperm(j) = 0_int_t
    end do
    k = 0_int_t
    do i = 1_int_t, n
        if (iperm(i) == 0_c_int) then
            k = k + 1_int_t
            pr(k) = i
        else
            j = int(iperm(i), int_t)
            jperm(j) = i
        end if
    end do
    k = 0_int_t
    do i = 1_int_t, n
        if (jperm(i) /= 0_int_t) cycle
        k = k + 1_int_t
        jdum = pr(k)
        iperm(jdum) = int(i, c_int)
    end do

    ret = 0_int_t
end function mc64bd_

!> Binary heap sift-up for node I (IWAY=1: max-heap, otherwise min-heap).
function mc64dd_(i, n, q, d, l, iway) bind(C, name="mc64dd_") result(ret)
    use superlu_kinds, only: dp, int_t
    implicit none
    integer(int_t) :: i, n, iway
    integer(int_t) :: q(*), l(*)
    real(dp) :: d(*)
    integer(int_t) :: ret

    real(dp) :: di
    integer(int_t) :: qk, pos, idum, posk

    di = d(i)
    pos = l(i)
    if (iway == 1_int_t) then
        do idum = 1_int_t, n
            if (pos <= 1_int_t) exit
            posk = pos / 2_int_t
            qk = q(posk)
            if (di <= d(qk)) exit
            q(pos) = qk
            l(qk) = pos
            pos = posk
        end do
    else
        do idum = 1_int_t, n
            if (pos <= 1_int_t) exit
            posk = pos / 2_int_t
            qk = q(posk)
            if (di >= d(qk)) exit
            q(pos) = qk
            l(qk) = pos
            pos = posk
        end do
    end if
    q(pos) = i
    l(i) = pos
    ret = 0_int_t
end function mc64dd_

!> Delete the root node from the binary heap (IWAY=1: max-heap, else min-heap).
function mc64ed_(qlen, n, q, d, l, iway) bind(C, name="mc64ed_") result(ret)
    use superlu_kinds, only: dp, int_t
    implicit none
    integer(int_t) :: qlen, n, iway
    integer(int_t) :: q(*), l(*)
    real(dp) :: d(*)
    integer(int_t) :: ret

    integer(int_t) :: i, pos, idum, posk
    real(dp) :: di, dk, dr

    i = q(qlen)
    di = d(i)
    qlen = qlen - 1_int_t
    pos = 1_int_t
    if (iway == 1_int_t) then
        do idum = 1_int_t, n
            posk = pos * 2_int_t
            if (posk > qlen) exit
            dk = d(q(posk))
            if (posk < qlen) then
                dr = d(q(posk + 1_int_t))
                if (dk < dr) then
                    posk = posk + 1_int_t
                    dk = dr
                end if
            end if
            if (di >= dk) exit
            q(pos) = q(posk)
            l(q(pos)) = pos
            pos = posk
        end do
    else
        do idum = 1_int_t, n
            posk = pos * 2_int_t
            if (posk > qlen) exit
            dk = d(q(posk))
            if (posk < qlen) then
                dr = d(q(posk + 1_int_t))
                if (dk > dr) then
                    posk = posk + 1_int_t
                    dk = dr
                end if
            end if
            if (di <= dk) exit
            q(pos) = q(posk)
            l(q(pos)) = pos
            pos = posk
        end do
    end if
    q(pos) = i
    l(i) = pos
    ret = 0_int_t
end function mc64ed_

!> Delete the element at position POS0 from the binary heap.
function mc64fd_(pos0, qlen, n, q, d, l, iway) bind(C, name="mc64fd_") result(ret)
    use superlu_kinds, only: dp, int_t
    implicit none
    integer(int_t) :: pos0, qlen, n, iway
    integer(int_t) :: q(*), l(*)
    real(dp) :: d(*)
    integer(int_t) :: ret

    integer(int_t) :: i, qk, pos, idum, posk
    real(dp) :: di, dk, dr

    if (qlen == pos0) then
        qlen = qlen - 1_int_t
        ret = 0_int_t
        return
    end if

    i = q(qlen)
    di = d(i)
    qlen = qlen - 1_int_t
    pos = pos0
    if (iway == 1_int_t) then
        do idum = 1_int_t, n
            if (pos <= 1_int_t) exit
            posk = pos / 2_int_t
            qk = q(posk)
            if (di <= d(qk)) exit
            q(pos) = qk
            l(qk) = pos
            pos = posk
        end do
        q(pos) = i
        l(i) = pos
        do idum = 1_int_t, n
            posk = pos * 2_int_t
            if (posk > qlen) exit
            dk = d(q(posk))
            if (posk < qlen) then
                dr = d(q(posk + 1_int_t))
                if (dk < dr) then
                    posk = posk + 1_int_t
                    dk = dr
                end if
            end if
            if (di >= dk) exit
            qk = q(posk)
            q(pos) = qk
            l(qk) = pos
            pos = posk
        end do
    else
        do idum = 1_int_t, n
            if (pos <= 1_int_t) exit
            posk = pos / 2_int_t
            qk = q(posk)
            if (di >= d(qk)) exit
            q(pos) = qk
            l(qk) = pos
            pos = posk
        end do
        q(pos) = i
        l(i) = pos
        do idum = 1_int_t, n
            posk = pos * 2_int_t
            if (posk > qlen) exit
            dk = d(q(posk))
            if (posk < qlen) then
                dr = d(q(posk + 1_int_t))
                if (dk > dr) then
                    posk = posk + 1_int_t
                    dk = dr
                end if
            end if
            if (di <= dk) exit
            qk = q(posk)
            q(pos) = qk
            l(qk) = pos
            pos = posk
        end do
    end if
    q(pos) = i
    l(i) = pos
    ret = 0_int_t
end function mc64fd_

!> Sort entries in each column of the sparse matrix by decreasing value.
function mc64rd_(n, ne, ip, irn, a) bind(C, name="mc64rd_") result(ret)
    use superlu_kinds, only: dp, int_t
    implicit none
    integer(int_t) :: n, ne
    integer(int_t) :: ip(*), irn(*)
    real(dp) :: a(*)
    integer(int_t) :: ret

    integer(int_t) :: j, k, r, s, hi, td, mid, clen, ipj, last, first
    integer(int_t) :: todo(50)
    real(dp) :: ha, key
    logical :: found_diff

    do j = 1_int_t, n
        clen = ip(j + 1_int_t) - ip(j)
        if (clen <= 1_int_t) cycle
        ipj = ip(j)
        ! Sort array roughly with partial quicksort
        if (clen >= 15_int_t) then
            todo(1) = ipj
            todo(2) = ipj + clen
            td = 2_int_t
            do
                first = todo(td - 1_int_t)
                last = todo(td)
                ! KEY is the smallest of two values present in [FIRST, LAST)
                key = a((first + last) / 2_int_t)
                found_diff = .false.
                do k = first, last - 1_int_t
                    ha = a(k)
                    if (ha == key) cycle
                    if (ha < key) key = ha
                    found_diff = .true.
                    exit
                end do
                if (.not. found_diff) then
                    ! Only one value found in interval, already sorted
                    td = td - 2_int_t
                else
                    ! Reorder [FIRST, LAST) so entries before MID are > KEY
                    mid = first
                    do k = first, last - 1_int_t
                        if (a(k) <= key) cycle
                        ha = a(mid)
                        a(mid) = a(k)
                        a(k) = ha
                        hi = irn(mid)
                        irn(mid) = irn(k)
                        irn(k) = hi
                        mid = mid + 1_int_t
                    end do
                    ! Stack the longest of the two subintervals first
                    if (mid - first >= last - mid) then
                        todo(td + 2_int_t) = last
                        todo(td + 1_int_t) = mid
                        todo(td) = mid
                    else
                        todo(td + 2_int_t) = mid
                        todo(td + 1_int_t) = first
                        todo(td) = last
                        todo(td - 1_int_t) = mid
                    end if
                    td = td + 2_int_t
                end if
                do while (td > 0_int_t)
                    if (todo(td) - todo(td - 1_int_t) >= 15_int_t) exit
                    td = td - 2_int_t
                end do
                if (td == 0_int_t) exit
            end do
        end if

        ! Complete sorting with straightforward insertion
        do r = ipj + 1_int_t, ipj + clen - 1_int_t
            if (a(r - 1_int_t) < a(r)) then
                ha = a(r)
                hi = irn(r)
                a(r) = a(r - 1_int_t)
                irn(r) = irn(r - 1_int_t)
                found_diff = .false.
                do s = r - 1_int_t, ipj + 1_int_t, -1_int_t
                    if (a(s - 1_int_t) < ha) then
                        a(s) = a(s - 1_int_t)
                        irn(s) = irn(s - 1_int_t)
                    else
                        a(s) = ha
                        irn(s) = hi
                        found_diff = .true.
                        exit
                    end if
                end do
                if (.not. found_diff) then
                    a(ipj) = ha
                    irn(ipj) = hi
                end if
            end if
        end do
    end do

    ret = 0_int_t
end function mc64rd_

!> Bottleneck matching (JOB = 3): binary search on sorted column values using
!> MC64U/UD maximum-cardinality matching.
function mc64sd_(n, ne, ip, irn, a, iperm, numx, w, clen, lenl, lenh, fc, &
                 iw, iw4) bind(C, name="mc64sd_") result(ret)
    use iso_c_binding, only: c_int
    use superlu_kinds, only: dp, sp, int_t
    use superlu_api, only: dmach, mc64qd_, mc64ud_
    use superlu_libc, only: c_string
    implicit none
    integer(int_t) :: n, ne, numx
    integer(int_t) :: ip(*), irn(*), w(*), clen(*), lenl(*), lenh(*)
    integer(int_t) :: fc(*), iw(*), iw4(*)
    integer(c_int) :: iperm(*)
    real(dp) :: a(*)
    integer(int_t) :: ret

    integer(int_t) :: i, j, k, l, ii, mode, cnt, num
    integer(int_t) :: nval, wlen, idum1, idum2, idum3, ret_sub
    real(dp) :: bval, bmin, bmax, rinf

    rinf = dmach(c_string("Overflow"))

    ! Compute a first maximum matching from scratch on whole matrix
    do j = 1_int_t, n
        fc(j) = j
        iw(j) = 0_int_t
        clen(j) = ip(j + 1_int_t) - ip(j)
    end do
    cnt = 1_int_t
    mode = 1_int_t
    numx = 0_int_t
    ret_sub = mc64ud_(cnt, mode, n, irn(1), ne, ip(1), clen(1), fc(1), iw(1), &
                      numx, n, iw4(1), iw4(n + 1_int_t), iw4(2_int_t * n + 1_int_t), &
                      iw4(3_int_t * n + 1_int_t))
    num = numx
    if (num /= n) then
        bmax = rinf
    else
        bmax = rinf
        do j = 1_int_t, n
            bval = 0.0_dp
            do k = ip(j), ip(j + 1_int_t) - 1_int_t
                if (a(k) > bval) bval = a(k)
            end do
            if (bval < bmax) bmax = bval
        end do
        ! NOTE(port): C uses float literal 1.001f promoted to double.
        bmax = bmax * real(1.001_sp, dp)
    end if

    bval = 0.0_dp
    bmin = 0.0_dp

    ! Initialize LENL, LEN, LENH, W, WLEN according to BMAX
    wlen = 0_int_t
    do j = 1_int_t, n
        l = ip(j + 1_int_t) - ip(j)
        lenh(j) = l
        clen(j) = l
        do k = ip(j), ip(j + 1_int_t) - 1_int_t
            if (a(k) < bmax) exit
        end do
        lenl(j) = k - ip(j)
        if (lenl(j) == l) cycle
        wlen = wlen + 1_int_t
        w(wlen) = j
    end do

    ! Main loop
    do idum1 = 1_int_t, ne
        if (num == numx) then
            ! Store maximum matching IW in IPERM
            do i = 1_int_t, n
                iperm(i) = int(iw(i), c_int)
            end do
            do idum2 = 1_int_t, ne
                bmin = bval
                if (bmax == bmin) go to 99
                ret_sub = mc64qd_(ip(1), lenl(1), clen(1), w(1), wlen, a(1), nval, bval)
                if (nval <= 1_int_t) go to 99
                k = 1_int_t
                do idum3 = 1_int_t, n
                    if (k > wlen) exit
                    j = w(k)
                    do ii = ip(j) + clen(j) - 1_int_t, ip(j) + lenl(j), -1_int_t
                        if (a(ii) >= bval) exit
                        i = irn(ii)
                        if (iw(i) /= j) cycle
                        iw(i) = 0_int_t
                        num = num - 1_int_t
                        fc(n - num) = j
                    end do
                    lenh(j) = clen(j)
                    clen(j) = ii - ip(j) + 1_int_t
                    if (lenl(j) == lenh(j)) then
                        w(k) = w(wlen)
                        wlen = wlen - 1_int_t
                    else
                        k = k + 1_int_t
                    end if
                end do
                if (num < numx) exit
            end do
            mode = 1_int_t
        else
            bmax = bval
            ret_sub = mc64qd_(ip(1), clen(1), lenh(1), w(1), wlen, a(1), nval, bval)
            if (nval == 0_int_t .or. bval == bmin) go to 99
            k = 1_int_t
            do idum3 = 1_int_t, n
                if (k > wlen) exit
                j = w(k)
                do ii = ip(j) + clen(j), ip(j) + lenh(j) - 1_int_t
                    if (a(ii) < bval) exit
                end do
                lenl(j) = clen(j)
                clen(j) = ii - ip(j)
                if (lenl(j) == lenh(j)) then
                    w(k) = w(wlen)
                    wlen = wlen - 1_int_t
                else
                    k = k + 1_int_t
                end if
            end do
            mode = 0_int_t
        end if
        cnt = cnt + 1_int_t
        ret_sub = mc64ud_(cnt, mode, n, irn(1), ne, ip(1), clen(1), fc(1), iw(1), &
                          num, numx, iw4(1), iw4(n + 1_int_t), iw4(2_int_t * n + 1_int_t), &
                          iw4(3_int_t * n + 1_int_t))
    end do

99  if (numx == n) then
        ret = 0_int_t
        return
    end if

    ! Matrix is structurally singular, complete IPERM (W, IW are work arrays)
    do j = 1_int_t, n
        w(j) = 0_int_t
    end do
    k = 0_int_t
    do i = 1_int_t, n
        if (iperm(i) == 0_c_int) then
            k = k + 1_int_t
            iw(k) = i
        else
            j = int(iperm(i), int_t)
            w(j) = i
        end if
    end do
    k = 0_int_t
    do j = 1_int_t, n
        if (w(j) /= 0_int_t) cycle
        k = k + 1_int_t
        idum1 = iw(k)
        iperm(idum1) = int(j, c_int)
    end do

    ret = 0_int_t
end function mc64sd_

!> Find at most 10 distinct values in columns W(1:WLEN) and return their median.
function mc64qd_(ip, lenl, lenh, w, wlen, a, nval, val) &
    bind(C, name="mc64qd_") result(ret)
    use superlu_kinds, only: dp, int_t
    implicit none
    integer(int_t) :: wlen, nval
    integer(int_t) :: ip(*), lenl(*), lenh(*), w(*)
    real(dp) :: a(*), val
    integer(int_t) :: ret

    integer(int_t) :: j, k, s, ii, pos
    real(dp) :: ha, split(10)
    logical :: present_in_split

    nval = 0_int_t
    outer: do k = 1_int_t, wlen
        j = w(k)
        do ii = ip(j) + lenl(j), ip(j) + lenh(j) - 1_int_t
            ha = a(ii)
            if (nval == 0_int_t) then
                split(1) = ha
                nval = 1_int_t
            else
                present_in_split = .false.
                pos = 1_int_t
                do s = nval, 1_int_t, -1_int_t
                    if (split(s) == ha) then
                        present_in_split = .true.
                        exit
                    end if
                    if (split(s) > ha) then
                        pos = s + 1_int_t
                        exit
                    end if
                end do
                if (present_in_split) cycle
                do s = nval, pos, -1_int_t
                    split(s + 1_int_t) = split(s)
                end do
                split(pos) = ha
                nval = nval + 1_int_t
            end if
            if (nval == 10_int_t) exit outer
        end do
    end do outer

    if (nval > 0_int_t) then
        val = split((nval + 1_int_t) / 2_int_t)
    end if
    ret = 0_int_t
end function mc64qd_

!> Maximum-cardinality matching via depth-first search (used by MC64S/SD).
function mc64ud_(id, mode, n, irn, lirn, ip, lenc, fc, iperm, num, numx, &
                 pr, arp, cv, out) bind(C, name="mc64ud_") result(ret)
    use superlu_kinds, only: int_t
    implicit none
    integer(int_t) :: id, mode, n, lirn, num, numx
    integer(int_t) :: irn(*), ip(*), lenc(*), fc(*), iperm(*)
    integer(int_t) :: pr(*), arp(*), cv(*), out(*)
    integer(int_t) :: ret

    integer(int_t) :: i, j, k, j1, ii, kk, id0, id1, in1, in2
    integer(int_t) :: nfc, num0, num1, num2, jord, last

    if (id == 1_int_t) then
        do i = 1_int_t, n
            cv(i) = 0_int_t
            arp(i) = 0_int_t
        end do
        num1 = n
        num2 = n
    else
        if (mode == 1_int_t) then
            do i = 1_int_t, n
                arp(i) = 0_int_t
            end do
        end if
        num1 = numx
        num2 = n - numx
    end if

    num0 = num
    nfc = 0_int_t
    id0 = (id - 1_int_t) * n

    do jord = num0 + 1_int_t, n
        id1 = id0 + jord
        j = fc(jord - num0)
        pr(j) = -1_int_t
        do k = 1_int_t, jord
            ! Look for a cheap assignment
            if (arp(j) < lenc(j)) then
                in1 = ip(j) + arp(j)
                in2 = ip(j) + lenc(j) - 1_int_t
                do ii = in1, in2
                    i = irn(ii)
                    if (iperm(i) == 0_int_t) go to 80
                end do
                arp(j) = lenc(j)
            end if
            ! Begin looking for assignment chain starting with column J
            out(j) = lenc(j) - 1_int_t
            do kk = 1_int_t, jord
                in1 = out(j)
                if (in1 >= 0_int_t) then
                    in2 = ip(j) + lenc(j) - 1_int_t
                    in1 = in2 - in1
                    do ii = in1, in2
                        i = irn(ii)
                        if (cv(i) == id1) cycle
                        j1 = j
                        j = iperm(i)
                        cv(i) = id1
                        pr(j) = j1
                        out(j1) = in2 - ii - 1_int_t
                        go to 70
                    end do
                end if
                ! Backtracking step
                j1 = pr(j)
                if (j1 == -1_int_t) then
                    nfc = nfc + 1_int_t
                    fc(nfc) = j
                    if (nfc > num2) then
                        last = jord
                        go to 101
                    end if
                    go to 100
                end if
                j = j1
            end do
70          continue
        end do

        ! New assignment is made
80      iperm(i) = j
        arp(j) = ii - ip(j) + 1_int_t
        num = num + 1_int_t
        do k = 1_int_t, jord
            j = pr(j)
            if (j == -1_int_t) exit
            ii = ip(j) + lenc(j) - out(j) - 2_int_t
            i = irn(ii)
            iperm(i) = j
        end do
        if (num == num1) then
            last = jord
            go to 101
        end if
100     continue
    end do
    last = n

    ! Complete FC before returning
101 do jord = last + 1_int_t, n
        nfc = nfc + 1_int_t
        fc(nfc) = fc(jord - num0)
    end do

    ret = 0_int_t
end function mc64ud_

!> Minimum-weight matching (used by JOB = 4 and JOB = 5) via shortest
!> augmenting paths with dual variables U and D (V).
function mc64wd_(n, ne, ip, irn, a, iperm, num, jperm, out, pr, q, l, u, d) &
    bind(C, name="mc64wd_") result(ret)
    use iso_c_binding, only: c_int
    use superlu_kinds, only: dp, int_t
    use superlu_api, only: dmach, mc64dd_, mc64ed_, mc64fd_
    use superlu_libc, only: c_string
    implicit none
    integer(int_t) :: n, ne, num
    integer(int_t) :: ip(*), irn(*), jperm(*), out(*), pr(*), q(*), l(*)
    integer(c_int) :: iperm(*)
    real(dp) :: a(*), u(*), d(*)
    integer(int_t) :: ret

    integer(int_t) :: c2, i, j, k, i0, k0, k1, k2, q0, ii, jj, kk
    integer(int_t) :: up, kk1, kk2, isp, jsp, low, jord, qlen, jdum, ret_sub
    real(dp) :: di, vj, dq0, csp, dmin, dnew, rinf

    c2 = 2_int_t
    rinf = dmach(c_string("Overflow"))

    ! Initialization
    num = 0_int_t
    do k = 1_int_t, n
        u(k) = rinf
        d(k) = 0.0_dp
        iperm(k) = 0_c_int
        jperm(k) = 0_int_t
        pr(k) = ip(k)
        l(k) = 0_int_t
    end do

    ! Initialize U(I)
    do j = 1_int_t, n
        do k = ip(j), ip(j + 1_int_t) - 1_int_t
            i = irn(k)
            if (a(k) > u(i)) cycle
            u(i) = a(k)
            iperm(i) = int(j, c_int)
            l(i) = k
        end do
    end do
    do i = 1_int_t, n
        j = int(iperm(i), int_t)
        if (j == 0_int_t) cycle
        iperm(i) = 0_c_int
        if (jperm(j) /= 0_int_t) cycle
        num = num + 1_int_t
        iperm(i) = int(j, c_int)
        jperm(j) = l(i)
    end do
    if (num == n) go to 1000

    ! Scan unassigned columns; improve assignment
    do j = 1_int_t, n
        if (jperm(j) /= 0_int_t) cycle
        k1 = ip(j)
        k2 = ip(j + 1_int_t) - 1_int_t
        if (k1 > k2) cycle
        vj = rinf
        do k = k1, k2
            i = irn(k)
            di = a(k) - u(i)
            if (di > vj) cycle
            if (.not. (di < vj .or. di == rinf)) then
                if (iperm(i) /= 0_c_int .or. iperm(i0) == 0_c_int) cycle
            end if
            vj = di
            i0 = i
            k0 = k
        end do
        d(j) = vj
        k = k0
        i = i0
        if (iperm(i) == 0_c_int) go to 90
        do k = k0, k2
            i = irn(k)
            if (a(k) - u(i) > vj) cycle
            jj = int(iperm(i), int_t)
            kk1 = pr(jj)
            kk2 = ip(jj + 1_int_t) - 1_int_t
            if (kk1 > kk2) cycle
            do kk = kk1, kk2
                ii = irn(kk)
                if (iperm(ii) > 0_c_int) cycle
                if (a(kk) - u(ii) <= d(jj)) go to 80
            end do
            pr(jj) = kk2 + 1_int_t
        end do
        cycle
80      jperm(jj) = kk
        iperm(ii) = int(jj, c_int)
        pr(jj) = kk + 1_int_t
90      num = num + 1_int_t
        jperm(j) = k
        iperm(i) = int(j, c_int)
        pr(j) = k + 1_int_t
    end do
    if (num == n) go to 1000

    ! Prepare for main loop
    do i = 1_int_t, n
        d(i) = rinf
        l(i) = 0_int_t
    end do

    ! Main loop: Dijkstra-like shortest augmenting path search
    do jord = 1_int_t, n
        if (jperm(jord) /= 0_int_t) cycle
        dmin = rinf
        qlen = 0_int_t
        low = n + 1_int_t
        up = n + 1_int_t
        csp = rinf
        j = jord
        pr(j) = -1_int_t

        ! Scan column J
        do k = ip(j), ip(j + 1_int_t) - 1_int_t
            i = irn(k)
            dnew = a(k) - u(i)
            if (dnew >= csp) cycle
            if (iperm(i) == 0_c_int) then
                csp = dnew
                isp = k
                jsp = j
            else
                if (dnew < dmin) dmin = dnew
                d(i) = dnew
                qlen = qlen + 1_int_t
                q(qlen) = k
            end if
        end do

        ! Initialize heap Q and Q2 with rows held in Q(1:QLEN)
        q0 = qlen
        qlen = 0_int_t
        do kk = 1_int_t, q0
            k = q(kk)
            i = irn(k)
            if (csp <= d(i)) then
                d(i) = rinf
                cycle
            end if
            if (d(i) <= dmin) then
                low = low - 1_int_t
                q(low) = i
                l(i) = low
            else
                qlen = qlen + 1_int_t
                l(i) = qlen
                ret_sub = mc64dd_(i, n, q(1), d(1), l(1), c2)
            end if
            jj = int(iperm(i), int_t)
            out(jj) = k
            pr(jj) = j
        end do

        do jdum = 1_int_t, num
            ! If Q2 is empty, extract rows from Q
            if (low == up) then
                if (qlen == 0_int_t) go to 160
                i = q(1)
                if (d(i) >= csp) go to 160
                dmin = d(i)
                do
                    ret_sub = mc64ed_(qlen, n, q(1), d(1), l(1), c2)
                    low = low - 1_int_t
                    q(low) = i
                    l(i) = low
                    if (qlen == 0_int_t) exit
                    i = q(1)
                    if (d(i) > dmin) exit
                end do
            end if
            ! Q0 is row whose distance D(Q0) to root is smallest
            q0 = q(up - 1_int_t)
            dq0 = d(q0)
            if (dq0 >= csp) go to 160
            up = up - 1_int_t
            ! Scan column that matches with row Q0
            j = int(iperm(q0), int_t)
            vj = dq0 - a(jperm(j)) + u(q0)
            do k = ip(j), ip(j + 1_int_t) - 1_int_t
                i = irn(k)
                if (l(i) >= up) cycle
                dnew = vj + a(k) - u(i)
                if (dnew >= csp) cycle
                if (iperm(i) == 0_c_int) then
                    csp = dnew
                    isp = k
                    jsp = j
                else
                    di = d(i)
                    if (di <= dnew) cycle
                    if (l(i) >= low) cycle
                    d(i) = dnew
                    if (dnew <= dmin) then
                        if (l(i) /= 0_int_t) then
                            ret_sub = mc64fd_(l(i), qlen, n, q(1), d(1), l(1), c2)
                        end if
                        low = low - 1_int_t
                        q(low) = i
                        l(i) = low
                    else
                        if (l(i) == 0_int_t) then
                            qlen = qlen + 1_int_t
                            l(i) = qlen
                        end if
                        ret_sub = mc64dd_(i, n, q(1), d(1), l(1), c2)
                    end if
                    jj = int(iperm(i), int_t)
                    out(jj) = k
                    pr(jj) = j
                end if
            end do
        end do

160     if (csp /= rinf) then
            ! Trace augmenting path backward in PR; update IPERM, JPERM
            num = num + 1_int_t
            i = irn(isp)
            iperm(i) = int(jsp, c_int)
            jperm(jsp) = isp
            j = jsp
            do jdum = 1_int_t, num
                jj = pr(j)
                if (jj == -1_int_t) exit
                k = out(j)
                i = irn(k)
                iperm(i) = int(jj, c_int)
                jperm(jj) = k
                j = jj
            end do
            ! Update U for rows in Q(UP:N)
            do kk = up, n
                i = q(kk)
                u(i) = u(i) + d(i) - csp
            end do
        end if

        do kk = low, n
            i = q(kk)
            d(i) = rinf
            l(i) = 0_int_t
        end do
        do kk = 1_int_t, qlen
            i = q(kk)
            d(i) = rinf
            l(i) = 0_int_t
        end do
    end do

    ! Set dual column variable in D(1:N)
1000 do j = 1_int_t, n
        k = jperm(j)
        if (k /= 0_int_t) then
            d(j) = a(k) - u(irn(k))
        else
            d(j) = 0.0_dp
        end if
        if (iperm(j) == 0_c_int) u(j) = 0.0_dp
    end do
    if (num == n) then
        ret = 0_int_t
        return
    end if

    ! Matrix is structurally singular, complete IPERM (JPERM, OUT are work arrays)
    do j = 1_int_t, n
        jperm(j) = 0_int_t
    end do
    k = 0_int_t
    do i = 1_int_t, n
        if (iperm(i) == 0_c_int) then
            k = k + 1_int_t
            out(k) = i
        else
            j = int(iperm(i), int_t)
            jperm(j) = i
        end if
    end do
    k = 0_int_t
    do j = 1_int_t, n
        if (jperm(j) /= 0_int_t) cycle
        k = k + 1_int_t
        jdum = out(k)
        iperm(jdum) = int(j, c_int)
    end do

    ret = 0_int_t
end function mc64wd_
