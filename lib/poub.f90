    subroutine raPsd2d_SD2_uw(img1, img2, MM, Zr, r, dr)
        integer, intent(in) :: MM
        real, intent(in) :: img1(:,:), img2(:,:)
        real, intent(out) :: Zr(:), r(:), dr
        integer :: N, M, dimDiff, dimMax, halfDim
        complex, allocatable :: imgf1(:,:), imgf2(:,:)
        real, allocatable :: imgfp(:,:)

        N = size(img1, 1)
        M = size(img1, 2)

        ! Compute power spectrum
        allocate(imgf1(N, M), imgf2(N, M))
        imgf1 = fftshift(fft2(img1))
        imgf2 = fftshift(fft2(img2))
        allocate(imgfp(N, M))
        imgfp = real(conjg(imgf1) * imgf2) / (N * M) ! Normalize

        ! Adjust PSD size
        dimDiff = abs(N - M)
        dimMax = max(N, M)
        ! Make square
        if (N > M) then
            ! More rows than columns
            if (mod(dimDiff, 2) == 0) then
                ! Even difference
                imgfp = [NaN(N, dimDiff / 2), imgfp, NaN(N, dimDiff / 2)]
            else
                ! Odd difference
                imgfp = [NaN(N, dimDiff / 2), imgfp, NaN(N, dimDiff / 2 + 1)]
            end if
        elseif (N < M) then
            ! More columns than rows
            if (mod(dimDiff, 2) == 0) then
                ! Even difference
                imgfp = [NaN(dimDiff / 2, M); imgfp; NaN(dimDiff / 2, M)]
            else
                ! Odd difference
                imgfp = [NaN(dimDiff / 2, M); imgfp; NaN(dimDiff / 2 + 1, M)]
            end if
        end if

        halfDim = floor(dimMax / 2) + 1 ! Only consider one half of spectrum (due to symmetry)
        N = dimMax
        dr = 1.0 / (MM - 1)
        call radialavg(imgfp, MM, Zr, r)
    end subroutine raPsd2d_SD2_uw

    subroutine radialavg(z, m, Zr, R, xo, yo)
        real, intent(in) :: z(:,:)
        integer, intent(in) :: m
        real, intent(out) :: Zr(:), R(:)
        real, optional, intent(in) :: xo, yo
        integer :: N, j, n
        real :: dr, rbins(m + 1)
        real, allocatable :: X(:,:), Y(:,:), r(:,:)
        logical, allocatable :: bins(:,:), nans(:,:)

        if (present(xo)) then
            xo = xo
        else
            xo = 0.0
        end if

        if (present(yo)) then
            yo = yo
        else
            yo = 0.0
        end if

        N = size(z, 1)
        allocate(X(N, N), Y(N, N))
        call meshgrid(-1.0, 1.0, N, X, Y)
        X = X - xo
        Y = Y - yo
        allocate(r(N, N))
        r = sqrt(X**2 + Y**2)

        dr = 1.0 / (m - 1)
        rbins = [(i * dr - dr / 2, i = 0, m)]
        R = (rbins(1:m) + rbins(2:m + 1)) / 2
        Zr = 0.0
        allocate(nans(N, N))
        nans = .not. isnan(z)

        ! loop over the bins, except the final (r=1) position
        do j = 1, m - 1
            bins = r >= rbins(j) .and. r < rbins(j + 1)
            bins = bins .and. nans
            n = count(bins)
            if (n /= 0) then
                Zr(j) = sum(z, mask = bins) / n
            else
                Zr(j) = NaN
            end if
        end do

        ! special case the last bin location to not average Z values for
        ! radial distances in the corners, beyond R=1
        bins = r >= rbins(m) .and. r <= 1
        bins = bins .and. nans
        n = count(bins)
        if (n /= 0) then
            Zr(m) = sum(z, mask = bins) / n
        else
            Zr(m) = NaN
        end if
    end subroutine radialavg

    ! Helper function to create a meshgrid similar to MATLAB's meshgrid
    subroutine meshgrid(xstart, xend, n, X, Y)
        real, intent(in) :: xstart, xend
        integer, intent(in) :: n
        real, intent(out) :: X(:,:), Y(:,:)
        integer :: i, j
        real :: step

        step = (xend - xstart) / (n - 1)
        do j = 1, n
            do i = 1, n
                X(i, j) = xstart + (i - 1) * step
                Y(i, j) = xstart + (j - 1) * step
            end do
        end do
    end subroutine meshgrid
