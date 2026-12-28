! Terrain kernels of the map preparation: the walks over a whole grid that numpy does slowly.
!
! Called from Python through ctypes (native.py), so every routine is bind(C) with plain
! arrays. Grids arrive row by row (C order), so here the column is the first index:
! a(col, row), row 1 at the northern edge. Flat cell numbers count from 0, as in numpy.
!
! Flow directions are ArcInfo codes. Neighbour k = 0..7 has code 2**k:
!   32 64 128      5 6 7
!   16  x   1      4 x 0
!    8  4   2      3 2 1
module rffm_terrain
  use, intrinsic :: iso_c_binding, only: c_int, c_int8_t, c_int64_t, c_double, c_float
  implicit none
  private

  integer, parameter :: i8 = c_int64_t, dp = c_double, sp = c_float
  integer, parameter :: drow(0:7) = [0, 1, 1, 1, 0, -1, -1, -1]
  integer, parameter :: dcol(0:7) = [1, 1, 0, -1, -1, -1, 0, 1]
  ! ArcInfo's choice among equally steep neighbours: W, N, S, E, SW, NW, NE, SE.
  integer, parameter :: ties(8) = [4, 6, 2, 0, 3, 5, 7, 1]
  real(dp), parameter :: root2 = sqrt(2.0_dp)

contains

  ! Raise every pit to the level at which it spills (Wang & Liu 2006, minimum slope 0).
  ! A priority queue takes the cells from the edge inwards, the lowest first.
  subroutine rffm_fill(nc, nr, z, valid, status) bind(C)
    integer(c_int), value :: nc, nr
    real(dp), intent(inout) :: z(nc, nr)
    integer(c_int8_t), intent(in) :: valid(nc, nr)
    integer(c_int), intent(out) :: status
    real(dp), allocatable :: hz(:)
    integer(i8), allocatable :: hc(:), pit(:)
    integer(c_int8_t), allocatable :: seen(:, :)
    integer(i8) :: n, m, cell, head, tail
    integer :: c, r, k, c2, r2
    real(dp) :: level

    n = int(nc, i8) * nr
    allocate (hz(n), hc(n), pit(n), seen(nc, nr), stat=status)
    if (status /= 0) then
      status = 1
      return
    end if
    m = 0
    seen = 0
    do r = 1, nr
      do c = 1, nc
        if (valid(c, r) == 0) cycle
        do k = 0, 7
          c2 = c + dcol(k)
          r2 = r + drow(k)
          if (inside(c2, r2, nc, nr)) then
            if (valid(c2, r2) /= 0) cycle
          end if
          seen(c, r) = 1
          call push(z(c, r), index_of(c, r, nc))
          exit
        end do
      end do
    end do
    head = 0
    tail = 0
    do
      ! Cells raised to the current level wait in a plain queue: none can be lower.
      if (head < tail) then
        head = head + 1
        cell = pit(head)
        if (head == tail) then
          head = 0
          tail = 0
        end if
      else if (m > 0) then
        call pop(cell)
      else
        exit
      end if
      c = int(mod(cell, int(nc, i8))) + 1
      r = int(cell / nc) + 1
      level = z(c, r)
      do k = 0, 7
        c2 = c + dcol(k)
        r2 = r + drow(k)
        if (.not. inside(c2, r2, nc, nr)) cycle
        if (valid(c2, r2) == 0 .or. seen(c2, r2) /= 0) cycle
        seen(c2, r2) = 1
        if (z(c2, r2) <= level) then
          z(c2, r2) = level
          tail = tail + 1
          pit(tail) = index_of(c2, r2, nc)
        else
          call push(z(c2, r2), index_of(c2, r2, nc))
        end if
      end do
    end do

  contains

    subroutine push(value, at)
      real(dp), intent(in) :: value
      integer(i8), intent(in) :: at
      integer(i8) :: i, up
      m = m + 1
      i = m
      do while (i > 1)
        up = i / 2
        if (hz(up) <= value) exit
        hz(i) = hz(up)
        hc(i) = hc(up)
        i = up
      end do
      hz(i) = value
      hc(i) = at
    end subroutine push

    subroutine pop(at)
      integer(i8), intent(out) :: at
      integer(i8) :: i, j, last
      real(dp) :: value
      at = hc(1)
      value = hz(m)
      last = hc(m)
      m = m - 1
      i = 1
      do
        j = 2 * i
        if (j > m) exit
        if (j < m) then
          if (hz(j + 1) < hz(j)) j = j + 1
        end if
        if (value <= hz(j)) exit
        hz(i) = hz(j)
        hc(i) = hc(j)
        i = j
      end do
      hz(i) = value
      hc(i) = last
    end subroutine pop

  end subroutine rffm_fill

  ! D8 with ArcInfo's rules; the same as d8.esri_flow_direction, which describes them.
  subroutine rffm_flow_direction(nc, nr, z, valid, dir, status) bind(C)
    integer(c_int), value :: nc, nr
    real(dp), intent(in) :: z(nc, nr)
    integer(c_int8_t), intent(in) :: valid(nc, nr)
    integer(i8), intent(out) :: dir(nc, nr)
    integer(c_int), intent(out) :: status
    integer(i8), allocatable :: now(:), later(:), swap(:)
    integer(c_int), allocatable :: ring(:, :)
    integer(i8) :: n_now, n_later, n_flat, i
    integer :: c, r, k, j, c2, r2, step, chosen
    real(dp) :: best, drop(0:7)
    logical :: out(0:7)
    integer, parameter :: pref(8) = [4, 6, 2, 0, 3, 5, 7, 1]  ! cardinals first

    allocate (ring(nc, nr), stat=status)
    if (status /= 0) then
      status = 1
      return
    end if
    dir = 0
    ring = 0        ! 0: no direction yet, else the step that gave one
    n_flat = 0
    do r = 1, nr
      do c = 1, nc
        if (valid(c, r) == 0) cycle
        best = -huge(1.0_dp)
        do k = 0, 7
          c2 = c + dcol(k)
          r2 = r + drow(k)
          out(k) = .true.
          if (inside(c2, r2, nc, nr)) out(k) = valid(c2, r2) == 0
          if (out(k)) cycle
          drop(k) = z(c, r) - z(c2, r2)
          if (mod(k, 2) == 1) drop(k) = drop(k) / root2
          best = max(best, drop(k))
        end do
        chosen = -1
        if (best > 0) then
          do j = 1, 8
            k = ties(j)
            if (out(k)) cycle
            if (drop(k) == best) then
              chosen = k
              exit
            end if
          end do
        else if (any(out)) then
          do j = 1, 8
            if (out(ties(j))) then
              chosen = ties(j)
              exit
            end if
          end do
        end if
        if (chosen >= 0) then
          dir(c, r) = ishft(1_i8, chosen)
          ring(c, r) = 1
        else if (best == 0) then
          n_flat = n_flat + 1
          ring(c, r) = -1   ! flat, waits
        end if
      end do
    end do
    if (n_flat == 0) return

    ! Flats: ring by ring from the cells that drain, through neighbours of equal elevation.
    allocate (now(n_flat), later(n_flat), stat=status)
    if (status /= 0) then
      status = 1
      return
    end if
    n_now = 0
    do r = 1, nr
      do c = 1, nc
        if (ring(c, r) /= -1) cycle
        if (exit_of(c, r, 2) < 0) cycle
        n_now = n_now + 1
        now(n_now) = index_of(c, r, nc)
      end do
    end do
    step = 2
    do while (n_now > 0)
      do i = 1, n_now
        c = int(mod(now(i), int(nc, i8))) + 1
        r = int(now(i) / nc) + 1
        dir(c, r) = ishft(1_i8, exit_of(c, r, step))
        ring(c, r) = step
      end do
      n_later = 0
      do i = 1, n_now
        c = int(mod(now(i), int(nc, i8))) + 1
        r = int(now(i) / nc) + 1
        do k = 0, 7
          c2 = c + dcol(k)
          r2 = r + drow(k)
          if (.not. inside(c2, r2, nc, nr)) cycle
          if (ring(c2, r2) /= -1) cycle
          if (z(c2, r2) /= z(c, r)) cycle
          ring(c2, r2) = -2     ! in the list of the next step
          n_later = n_later + 1
          later(n_later) = index_of(c2, r2, nc)
        end do
      end do
      call move_alloc(now, swap)
      call move_alloc(later, now)
      call move_alloc(swap, later)
      n_now = n_later
      step = step + 1
    end do

  contains

    ! The neighbour of equal elevation that got its direction before this step, or -1.
    integer function exit_of(col, row, before) result(k)
      integer, intent(in) :: col, row, before
      integer :: n, cc, rr
      do n = 1, 8
        k = pref(n)
        cc = col + dcol(k)
        rr = row + drow(k)
        if (.not. inside(cc, rr, nc, nr)) cycle
        if (ring(cc, rr) < 1 .or. ring(cc, rr) >= before) cycle
        if (z(cc, rr) == z(col, row)) return
      end do
      k = -1
    end function exit_of

  end subroutine rffm_flow_direction

  ! The valid cells from the divides to the outlets. n_order < number of valid cells: a loop.
  subroutine rffm_order(n, down, valid, order, n_order, status) bind(C)
    integer(i8), value :: n
    integer(i8), intent(in) :: down(0:n - 1)
    integer(c_int8_t), intent(in) :: valid(0:n - 1)
    integer(i8), intent(out) :: order(0:n - 1), n_order
    integer(c_int), intent(out) :: status
    integer(c_int8_t), allocatable :: waits(:)
    integer(i8) :: i, head, d

    n_order = 0
    allocate (waits(0:n - 1), stat=status)
    if (status /= 0) then
      status = 1
      return
    end if
    waits = 0
    do i = 0, n - 1
      if (down(i) >= 0) waits(down(i)) = waits(down(i)) + 1_c_int8_t
    end do
    do i = 0, n - 1
      if (valid(i) == 0 .or. waits(i) /= 0) cycle
      order(n_order) = i
      n_order = n_order + 1
    end do
    head = 0
    do while (head < n_order)
      d = down(order(head))
      head = head + 1
      if (d < 0) cycle
      waits(d) = waits(d) - 1_c_int8_t
      if (waits(d) == 0) then
        order(n_order) = d
        n_order = n_order + 1
      end if
    end do
  end subroutine rffm_order

  ! acc(downstream) = acc(downstream) + acc(cell) + weight(cell); acc holds the start values.
  subroutine rffm_accumulate(n, n_order, down, order, weight, acc) bind(C)
    integer(i8), value :: n, n_order
    integer(i8), intent(in) :: down(0:n - 1), order(0:n_order - 1)
    real(dp), intent(in) :: weight(0:n - 1)
    real(dp), intent(inout) :: acc(0:n - 1)
    integer(i8) :: i, cell, d
    do i = 0, n_order - 1
      cell = order(i)
      d = down(cell)
      if (d >= 0) acc(d) = acc(d) + acc(cell) + weight(cell)
    end do
  end subroutine rffm_accumulate

  ! total(cell) = total(downstream) + part(cell), from the outlets up.
  subroutine rffm_sum_downstream(n, n_order, down, order, part, total) bind(C)
    integer(i8), value :: n, n_order
    integer(i8), intent(in) :: down(0:n - 1), order(0:n_order - 1)
    real(dp), intent(in) :: part(0:n - 1)
    real(dp), intent(inout) :: total(0:n - 1)
    integer(i8) :: i, cell, d
    do i = n_order - 1, 0, -1
      cell = order(i)
      d = down(cell)
      if (d >= 0) total(cell) = total(d) + part(cell)
    end do
  end subroutine rffm_sum_downstream

  ! Each cell without a label takes the first one downstream.
  subroutine rffm_labels_upstream(n, n_order, down, order, label) bind(C)
    integer(i8), value :: n, n_order
    integer(i8), intent(in) :: down(0:n - 1), order(0:n_order - 1)
    integer(i8), intent(inout) :: label(0:n - 1)
    integer(i8) :: i, cell, d
    do i = n_order - 1, 0, -1
      cell = order(i)
      d = down(cell)
      if (d >= 0 .and. label(cell) == 0) label(cell) = label(d)
    end do
  end subroutine rffm_labels_upstream

  ! Stream cells hand their link number down, up to the head of the next link.
  subroutine rffm_links_downstream(n, n_order, down, order, stream, head, link) bind(C)
    integer(i8), value :: n, n_order
    integer(i8), intent(in) :: down(0:n - 1), order(0:n_order - 1)
    integer(c_int8_t), intent(in) :: stream(0:n - 1), head(0:n - 1)
    integer(i8), intent(inout) :: link(0:n - 1)
    integer(i8) :: i, cell, d
    do i = 0, n_order - 1
      cell = order(i)
      d = down(cell)
      if (d < 0 .or. stream(cell) == 0) cycle
      if (stream(d) /= 0 .and. head(d) == 0) link(d) = link(cell)
    end do
  end subroutine rffm_links_downstream

  ! Slope in percent by Horn's method, as `gdaldem slope -p -compute_edges`: single
  ! precision; a neighbour without a value counts as the cell itself, and one outside the
  ! grid continues the line through the two cells inside.
  subroutine rffm_slope(nc, nr, z, valid, cellsize, slope) bind(C)
    integer(c_int), value :: nc, nr
    real(dp), intent(in) :: z(nc, nr)
    integer(c_int8_t), intent(in) :: valid(nc, nr)
    real(dp), value :: cellsize
    real(dp), intent(inout) :: slope(nc, nr)
    real(sp) :: w(-1:1, -1:1), a, b
    real(dp) :: dx, dy
    logical :: known, known2
    integer :: c, r, i, j, c1, r1

    do r = 1, nr
      do c = 1, nc
        if (valid(c, r) == 0) cycle
        do j = -1, 1
          do i = -1, 1
            c1 = c + i
            r1 = r + j
            if (r1 < 1 .or. r1 > nr) then
              ! GDAL keeps the column inside the grid in the first and last row.
              c1 = min(max(c1, 1), nc)
              call value(c1, r, a, known)
              call value(c1, r - j, b, known2)
            else if (c1 < 1 .or. c1 > nc) then
              call value(c, r1, a, known)
              call value(c - i, r1, b, known2)
            else
              call value(c1, r1, a, known)
              b = a
              known2 = known
            end if
            if ((r == 1 .or. r == nr) .and. (c1 < 1 .or. c1 > nc)) then
              call value(c, r1, a, known)
              b = a
              known2 = known
            end if
            if (known .and. known2) then
              w(i, j) = 2 * a - b
            else
              w(i, j) = real(z(c, r), sp)
            end if
          end do
        end do
        dx = real((w(-1, -1) + w(-1, 0) + w(-1, 0) + w(-1, 1)) &
                  - (w(1, -1) + w(1, 0) + w(1, 0) + w(1, 1)), dp) / cellsize
        dy = real((w(-1, 1) + w(0, 1) + w(0, 1) + w(1, 1)) &
                  - (w(-1, -1) + w(0, -1) + w(0, -1) + w(1, -1)), dp) / cellsize
        slope(c, r) = real(100 * sqrt(dx * dx + dy * dy) / 8, sp)
      end do
    end do

  contains

    subroutine value(col, row, v, ok)
      integer, intent(in) :: col, row
      real(sp), intent(out) :: v
      logical, intent(out) :: ok
      v = 0
      ok = .false.
      if (.not. inside(col, row, nc, nr)) return
      ok = valid(col, row) /= 0
      if (ok) v = real(z(col, row), sp)
    end subroutine value

  end subroutine rffm_slope

  ! Number (from 0) of the station nearest to each cell centre; the first one on a tie.
  ! Row by row: the station of the cell before gives a first bound.
  subroutine rffm_nearest(nc, nr, ns, xll, yll, cellsize, x, y, mask, nearest) bind(C)
    integer(c_int), value :: nc, nr, ns
    real(dp), value :: xll, yll, cellsize
    real(dp), intent(in) :: x(0:ns - 1), y(0:ns - 1)
    integer(c_int8_t), intent(in) :: mask(nc, nr)
    integer(i8), intent(inout) :: nearest(nc, nr)
    real(dp) :: px, dy2(0:ns - 1), d, best
    integer :: c, r, s, at, last

    last = 0
    do r = 1, nr
      dy2 = (yll + (nr - r + 0.5_dp) * cellsize - y)**2
      do c = 1, nc
        if (mask(c, r) == 0) cycle
        px = xll + (c - 0.5_dp) * cellsize
        at = last
        best = (px - x(last))**2 + dy2(last)
        do s = 0, ns - 1
          if (dy2(s) > best) cycle
          d = (px - x(s))**2 + dy2(s)
          if (d < best .or. (d == best .and. s < at)) then
            best = d
            at = s
          end if
        end do
        nearest(c, r) = at
        last = at
      end do
    end do
  end subroutine rffm_nearest

  pure logical function inside(c, r, nc, nr)
    integer, intent(in) :: c, r, nc, nr
    inside = c >= 1 .and. c <= nc .and. r >= 1 .and. r <= nr
  end function inside

  pure integer(i8) function index_of(c, r, nc)
    integer, intent(in) :: c, r, nc
    index_of = int(r - 1, i8) * nc + c - 1
  end function index_of

end module rffm_terrain
