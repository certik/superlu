!> Translation of SRC/mmd.c (Joseph W.H. Liu's GENMMD).
!>
!> Multiple Minimum External Degree ordering:
!>   - genmmd_     : top-level MMD driver
!>   - slu_mmdint_ : initialization
!>   - slu_mmdelm_ : elimination & quotient graph transformation
!>   - slu_mmdupd_ : degree update after multiple elimination
!>   - slu_mmdnum_ : final numbering to produce perm and invp

function genmmd_(neqns, xadj, adjncy, invp, perm, delta, dhead, qsize, &
                 llist, marker, maxint, nofsub) bind(C, name="genmmd_") &
    result(res)
    use iso_c_binding, only: c_int
    use superlu_kinds, only: int_t
    use superlu_api, only: slu_mmdint_, slu_mmdelm_, slu_mmdupd_, slu_mmdnum_
    implicit none
    integer(c_int), intent(in) :: neqns
    integer(int_t), intent(inout) :: xadj(*)
    integer(int_t), intent(inout) :: adjncy(*)
    integer(c_int), intent(inout) :: invp(*)
    integer(c_int), intent(inout) :: perm(*)
    integer(int_t), intent(in) :: delta
    integer(int_t), intent(inout) :: dhead(*)
    integer(int_t), intent(inout) :: qsize(*)
    integer(int_t), intent(inout) :: llist(*)
    integer(int_t), intent(inout) :: marker(*)
    integer(int_t), intent(in) :: maxint
    integer(int_t), intent(out) :: nofsub
    integer(c_int) :: res

    integer(int_t) :: mdeg, ehead, i, mdlmt, mdnode, nextmd, tag, num
    integer(c_int) :: ierr

    res = 0
    if (neqns <= 0) return

    ! Initialization for the minimum degree algorithm.
    nofsub = 0
    ierr = slu_mmdint_(neqns, xadj, adjncy, dhead, invp, perm, qsize, &
                       llist, marker)

    ! NUM counts the number of ordered nodes plus 1.
    num = 1

    ! Eliminate all isolated nodes.
    nextmd = dhead(1)
    do while (nextmd > 0)
        mdnode = nextmd
        nextmd = int(invp(mdnode), int_t)
        marker(mdnode) = maxint
        invp(mdnode) = int(-num, c_int)
        num = num + 1
    end do

    ! Search for node of the minimum degree.
    if (num > int(neqns, int_t)) then
        ierr = slu_mmdnum_(neqns, perm, invp, qsize)
        return
    end if

    tag = 1
    dhead(1) = 0
    mdeg = 2

    outer: do
        do while (dhead(mdeg) <= 0)
            mdeg = mdeg + 1
        end do

        ! Use value of delta to set up mdlmt, which governs when a degree
        ! update is to be performed.
        mdlmt = mdeg + delta
        ehead = 0

        elim_loop: do
            mdnode = dhead(mdeg)
            if (mdnode <= 0) then
                mdeg = mdeg + 1
                if (mdeg > mdlmt) exit elim_loop
                cycle elim_loop
            end if

            ! Remove mdnode from the degree structure.
            nextmd = int(invp(mdnode), int_t)
            dhead(mdeg) = nextmd
            if (nextmd > 0) then
                perm(nextmd) = int(-mdeg, c_int)
            end if
            invp(mdnode) = int(-num, c_int)
            nofsub = nofsub + mdeg + qsize(mdnode) - 2
            if (num + qsize(mdnode) > int(neqns, int_t)) then
                exit outer
            end if

            ! Eliminate mdnode and perform quotient graph transformation.
            ! Reset tag value if necessary.
            tag = tag + 1
            if (tag >= maxint) then
                tag = 1
                do i = 1, int(neqns, int_t)
                    if (marker(i) < maxint) marker(i) = 0
                end do
            end if

            ierr = slu_mmdelm_(mdnode, xadj, adjncy, dhead, invp, perm, &
                               qsize, llist, marker, maxint, tag)
            num = num + qsize(mdnode)
            llist(mdnode) = ehead
            ehead = mdnode
            if (delta < 0) exit elim_loop
        end do elim_loop

        ! Update degrees of the nodes involved in the minimum degree
        ! nodes elimination.
        if (num > int(neqns, int_t)) exit outer
        ierr = slu_mmdupd_(ehead, neqns, xadj, adjncy, delta, mdeg, dhead, &
                           invp, perm, qsize, llist, marker, maxint, tag)
    end do outer

    ierr = slu_mmdnum_(neqns, perm, invp, qsize)
end function genmmd_


!> Initialization for multiple minimum degree.
function slu_mmdint_(neqns, xadj, adjncy, dhead, dforw, dbakw, qsize, &
                     llist, marker) bind(C, name="slu_mmdint_") result(res)
    use iso_c_binding, only: c_int
    use superlu_kinds, only: int_t
    implicit none
    integer(c_int), intent(in) :: neqns
    integer(int_t), intent(in) :: xadj(*)
    integer(int_t), intent(in) :: adjncy(*)
    integer(int_t), intent(inout) :: dhead(*)
    integer(c_int), intent(inout) :: dforw(*)
    integer(c_int), intent(inout) :: dbakw(*)
    integer(int_t), intent(inout) :: qsize(*)
    integer(int_t), intent(inout) :: llist(*)
    integer(int_t), intent(inout) :: marker(*)
    integer(c_int) :: res

    integer(c_int) :: ndeg, node, fnode

    do node = 1, neqns
        dhead(node) = 0
        qsize(node) = 1
        marker(node) = 0
        llist(node) = 0
    end do

    ! Initialize the degree doubly linked lists.
    do node = 1, neqns
        ndeg = int(xadj(node + 1) - xadj(node) + 1, c_int)
        fnode = int(dhead(ndeg), c_int)
        dforw(node) = fnode
        dhead(ndeg) = int(node, int_t)
        if (fnode > 0) then
            dbakw(fnode) = node
        end if
        dbakw(node) = -ndeg
    end do

    res = 0
end function slu_mmdint_


!> Eliminate mdnode and transform the quotient graph.
function slu_mmdelm_(mdnode, xadj, adjncy, dhead, dforw, dbakw, qsize, &
                     llist, marker, maxint, tag) bind(C, name="slu_mmdelm_") &
    result(res)
    use iso_c_binding, only: c_int
    use superlu_kinds, only: int_t
    implicit none
    integer(int_t), intent(in) :: mdnode
    integer(int_t), intent(in) :: xadj(*)
    integer(int_t), intent(inout) :: adjncy(*)
    integer(int_t), intent(inout) :: dhead(*)
    integer(c_int), intent(inout) :: dforw(*)
    integer(c_int), intent(inout) :: dbakw(*)
    integer(int_t), intent(inout) :: qsize(*)
    integer(int_t), intent(inout) :: llist(*)
    integer(int_t), intent(inout) :: marker(*)
    integer(int_t), intent(in) :: maxint
    integer(int_t), intent(in) :: tag
    integer(c_int) :: res

    integer(int_t) :: node, link, rloc, rlmt, i, j, nabor, rnode, elmnt, &
                      xqnbr, istop, jstop, istrt, jstrt, nxnode, pvnode, &
                      nqnbrs, npv

    ! Find reachable set and place in data structure.
    marker(mdnode) = tag
    istrt = xadj(mdnode)
    istop = xadj(mdnode + 1) - 1

    elmnt = 0
    rloc = istrt
    rlmt = istop
    do i = istrt, istop
        nabor = adjncy(i)
        if (nabor == 0) exit
        if (marker(nabor) >= tag) cycle
        marker(nabor) = tag
        if (dforw(nabor) < 0) then
            llist(nabor) = elmnt
            elmnt = nabor
        else
            adjncy(rloc) = nabor
            rloc = rloc + 1
        end if
    end do

    ! Merge with reachable nodes from generalized elements.
    do while (elmnt > 0)
        adjncy(rlmt) = -elmnt
        link = elmnt
        chunk_loop: do
            jstrt = xadj(link)
            jstop = xadj(link + 1) - 1
            do j = jstrt, jstop
                node = adjncy(j)
                link = -node
                if (node < 0) cycle chunk_loop
                if (node == 0) exit chunk_loop
                if (marker(node) >= tag .or. dforw(node) < 0) cycle
                marker(node) = tag
                ! Use storage from eliminated nodes if necessary.
                do while (rloc >= rlmt)
                    link = -adjncy(rlmt)
                    rloc = xadj(link)
                    rlmt = xadj(link + 1) - 1
                end do
                adjncy(rloc) = node
                rloc = rloc + 1
            end do
            exit chunk_loop
        end do chunk_loop
        elmnt = llist(elmnt)
    end do

    if (rloc <= rlmt) then
        adjncy(rloc) = 0
    end if

    ! For each node in the reachable set, update degree list and purge
    ! inactive quotient neighbors.
    link = mdnode
    reach_loop: do
        istrt = xadj(link)
        istop = xadj(link + 1) - 1
        do i = istrt, istop
            rnode = adjncy(i)
            link = -rnode
            if (rnode < 0) cycle reach_loop
            if (rnode == 0) exit reach_loop

            ! If rnode is in the degree list structure, remove it.
            pvnode = int(dbakw(rnode), int_t)
            if (pvnode /= 0 .and. pvnode /= -maxint) then
                nxnode = int(dforw(rnode), int_t)
                if (nxnode > 0) then
                    dbakw(nxnode) = int(pvnode, c_int)
                end if
                if (pvnode > 0) then
                    dforw(pvnode) = int(nxnode, c_int)
                end if
                npv = -pvnode
                if (pvnode < 0) then
                    dhead(npv) = nxnode
                end if
            end if

            ! Purge inactive quotient nabors of rnode.
            jstrt = xadj(rnode)
            jstop = xadj(rnode + 1) - 1
            xqnbr = jstrt
            do j = jstrt, jstop
                nabor = adjncy(j)
                if (nabor == 0) exit
                if (marker(nabor) >= tag) cycle
                adjncy(xqnbr) = nabor
                xqnbr = xqnbr + 1
            end do

            ! If no active nabor after purging, merge rnode with mdnode.
            nqnbrs = xqnbr - jstrt
            if (nqnbrs <= 0) then
                qsize(mdnode) = qsize(mdnode) + qsize(rnode)
                qsize(rnode) = 0
                marker(rnode) = maxint
                dforw(rnode) = int(-mdnode, c_int)
                dbakw(rnode) = int(-maxint, c_int)
            else
                ! Flag rnode for degree update, and add mdnode as nabor.
                dforw(rnode) = int(nqnbrs + 1, c_int)
                dbakw(rnode) = 0
                adjncy(xqnbr) = mdnode
                xqnbr = xqnbr + 1
                if (xqnbr <= jstop) then
                    adjncy(xqnbr) = 0
                end if
            end if
        end do
        exit reach_loop
    end do reach_loop

    res = 0
end function slu_mmdelm_


!> Update degrees of nodes after a multiple elimination step.
function slu_mmdupd_(ehead, neqns, xadj, adjncy, delta, mdeg, dhead, &
                     dforw, dbakw, qsize, llist, marker, maxint, tag) &
    bind(C, name="slu_mmdupd_") result(res)
    use iso_c_binding, only: c_int
    use superlu_kinds, only: int_t
    implicit none
    integer(int_t), intent(in) :: ehead
    integer(c_int), intent(in) :: neqns
    integer(int_t), intent(in) :: xadj(*)
    integer(int_t), intent(in) :: adjncy(*)
    integer(int_t), intent(in) :: delta
    integer(int_t), intent(inout) :: mdeg
    integer(int_t), intent(inout) :: dhead(*)
    integer(c_int), intent(inout) :: dforw(*)
    integer(c_int), intent(inout) :: dbakw(*)
    integer(int_t), intent(inout) :: qsize(*)
    integer(int_t), intent(inout) :: llist(*)
    integer(int_t), intent(inout) :: marker(*)
    integer(int_t), intent(in) :: maxint
    integer(int_t), intent(inout) :: tag
    integer(c_int) :: res

    integer(int_t) :: node, mtag, link, mdeg0, i, j, enode, fnode, nabor, &
                      elmnt, istop, jstop, q2head, istrt, jstrt, qxhead, &
                      deg, deg0

    mdeg0 = mdeg + delta
    elmnt = ehead

    ! For each newly formed element:
    do while (elmnt > 0)
        mtag = tag + mdeg0
        if (mtag >= maxint) then
            tag = 1
            do i = 1, int(neqns, int_t)
                if (marker(i) < maxint) marker(i) = 0
            end do
            mtag = tag + mdeg0
        end if

        ! Create two linked lists from nodes associated with elmnt:
        ! Q2HEAD (two nabors) and QXHEAD (more than two nabors).
        q2head = 0
        qxhead = 0
        deg0 = 0
        link = elmnt
        build_lists: do
            istrt = xadj(link)
            istop = xadj(link + 1) - 1
            do i = istrt, istop
                enode = adjncy(i)
                link = -enode
                if (enode < 0) cycle build_lists
                if (enode == 0) exit build_lists
                if (qsize(enode) == 0) cycle
                deg0 = deg0 + qsize(enode)
                marker(enode) = mtag
                if (dbakw(enode) /= 0) cycle
                if (dforw(enode) == 2) then
                    llist(enode) = q2head
                    q2head = enode
                else
                    llist(enode) = qxhead
                    qxhead = enode
                end if
            end do
            exit build_lists
        end do build_lists

        ! For each enode in Q2 list:
        enode = q2head
        do while (enode > 0)
            if (dbakw(enode) == 0) then
                tag = tag + 1
                deg = deg0

                ! Identify the other adjacent element nabor.
                istrt = xadj(enode)
                nabor = adjncy(istrt)
                if (nabor == elmnt) then
                    nabor = adjncy(istrt + 1)
                end if

                link = nabor
                if (dforw(nabor) >= 0) then
                    deg = deg + qsize(nabor)
                else
                    ! For each node in the 2nd element:
                    q2_elem: do
                        istrt = xadj(link)
                        istop = xadj(link + 1) - 1
                        do i = istrt, istop
                            node = adjncy(i)
                            link = -node
                            if (node == enode) cycle
                            if (node < 0) cycle q2_elem
                            if (node == 0) exit q2_elem
                            if (qsize(node) == 0) cycle
                            if (marker(node) < tag) then
                                marker(node) = tag
                                deg = deg + qsize(node)
                            else
                                ! Node is indistinguishable or outmatched.
                                if (dbakw(node) /= 0) cycle
                                if (dforw(node) == 2) then
                                    qsize(enode) = qsize(enode) + qsize(node)
                                    qsize(node) = 0
                                    marker(node) = maxint
                                    dforw(node) = int(-enode, c_int)
                                    dbakw(node) = int(-maxint, c_int)
                                else
                                    if (dbakw(node) == 0) then
                                        dbakw(node) = int(-maxint, c_int)
                                    end if
                                end if
                            end if
                        end do
                        exit q2_elem
                    end do q2_elem
                end if

                ! Update external degree of enode in degree structure.
                deg = deg - qsize(enode) + 1
                fnode = dhead(deg)
                dforw(enode) = int(fnode, c_int)
                dbakw(enode) = int(-deg, c_int)
                if (fnode > 0) then
                    dbakw(fnode) = int(enode, c_int)
                end if
                dhead(deg) = enode
                if (deg < mdeg) mdeg = deg
            end if
            enode = llist(enode)
        end do

        ! For each enode in QX list:
        enode = qxhead
        do while (enode > 0)
            if (dbakw(enode) == 0) then
                tag = tag + 1
                deg = deg0

                ! For each unmarked nabor of enode:
                istrt = xadj(enode)
                istop = xadj(enode + 1) - 1
                do i = istrt, istop
                    nabor = adjncy(i)
                    if (nabor == 0) exit
                    if (marker(nabor) >= tag) cycle
                    marker(nabor) = tag
                    link = nabor
                    if (dforw(nabor) >= 0) then
                        deg = deg + qsize(nabor)
                    else
                        qx_elem: do
                            jstrt = xadj(link)
                            jstop = xadj(link + 1) - 1
                            do j = jstrt, jstop
                                node = adjncy(j)
                                link = -node
                                if (node < 0) cycle qx_elem
                                if (node == 0) exit qx_elem
                                if (marker(node) >= tag) cycle
                                marker(node) = tag
                                deg = deg + qsize(node)
                            end do
                            exit qx_elem
                        end do qx_elem
                    end if
                end do

                ! Update external degree of enode in degree structure.
                deg = deg - qsize(enode) + 1
                fnode = dhead(deg)
                dforw(enode) = int(fnode, c_int)
                dbakw(enode) = int(-deg, c_int)
                if (fnode > 0) then
                    dbakw(fnode) = int(enode, c_int)
                end if
                dhead(deg) = enode
                if (deg < mdeg) mdeg = deg
            end if
            enode = llist(enode)
        end do

        tag = mtag
        elmnt = llist(elmnt)
    end do

    res = 0
end function slu_mmdupd_


!> Final step: produce permutation and inverse permutation vectors.
function slu_mmdnum_(neqns, perm, invp, qsize) bind(C, name="slu_mmdnum_") &
    result(res)
    use iso_c_binding, only: c_int
    use superlu_kinds, only: int_t
    implicit none
    integer(c_int), intent(in) :: neqns
    integer(c_int), intent(inout) :: perm(*)
    integer(c_int), intent(inout) :: invp(*)
    integer(int_t), intent(in) :: qsize(*)
    integer(c_int) :: res

    integer(int_t) :: node, root, nextf, father, nqsize, num

    do node = 1, int(neqns, int_t)
        nqsize = qsize(node)
        if (nqsize <= 0) then
            perm(node) = invp(node)
        else
            perm(node) = -invp(node)
        end if
    end do

    ! For each node which has been merged:
    do node = 1, int(neqns, int_t)
        if (perm(node) > 0) cycle

        ! Trace the merged tree until one which has not been merged (root).
        father = node
        do while (perm(father) <= 0)
            father = int(-perm(father), int_t)
        end do

        ! Number node after root.
        root = father
        num = int(perm(root), int_t) + 1
        invp(node) = int(-num, c_int)
        perm(root) = int(num, c_int)

        ! Shorten the merged tree.
        father = node
        do
            nextf = int(-perm(father), int_t)
            if (nextf <= 0) exit
            perm(father) = int(-root, c_int)
            father = nextf
        end do
    end do

    ! Ready to compute perm.
    do node = 1, int(neqns, int_t)
        num = int(-invp(node), int_t)
        invp(node) = int(num, c_int)
        perm(num) = int(node, c_int)
    end do

    res = 0
end function slu_mmdnum_
