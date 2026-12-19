"""
    stacking(
        wid::Int,
        len::Int,
        ref_col::Int,
        ref_row::Int,
        intlist::String;
        wavelength::Real=5.55
    )

Computes the linear deformation rate [cm/year] using stacking as:
    v = lambda/(4*pi) * sum(psi)/sum(dt)

Also computes the linear deformation rate [cm/year] using linear SBAS as:
    v = lambda/(4*pi) * sum(psi*dt)/sum(dt^2)

Pairs named `date2_date1` (reversed chronological order) are negated before 
stacking, so either naming order may appear in `intlist`.

# Positional Arguments
- `wid`: `Int` width of unwrapped interferograms (in pixels)
- `len`: `Int` length of unwrapped interferograms (in pixels)
- `ref_col`: `Int` column location of the reference pixel
- `ref_row`: `Int` row location of the reference pixel
- `intlist`: `String` path to the file containing the list of files

# Optional Arguments
- `wavelength`: `Real` wavelength of sensor (in cm, default is `5.55`)

# Returns
`stack_rate.un`: file of standard `unwrapped interferogram` format containing 
the average amplitude (band 1) and the stacking deformation rate (in cm/year, 
band 2).

`sbas_rate.un`: file of standard `unwrapped interferogram` format containing 
the average amplitude (band 1) and the linear-SBAS deformation rate (in 
cm/year, band 2). This is the OLS fit through the origin over the 
interferogram pairs.
"""
function stacking(
    wid::Int,
    len::Int,
    ref_col::Int,
    ref_row::Int,
    intlist::String;
    wavelength::Real=5.55
)
    # Buffers
    raw = Matrix{Float32}(undef, 2 * wid, len)
    amp = Matrix{Float32}(undef, len, wid)
    psi = Matrix{Float32}(undef, len, wid)
    amp_sum = zeros(Float32, len, wid)
    psi_sum = zeros(Float32, len, wid)
    psidt_sum = zeros(Float32, len, wid)
    dtsum_day = zeros(Float32, len, wid)
    dt2sum_day = zeros(Float32, len, wid)
    sbas_rate = Matrix{Float32}(undef, len, wid)
    stack_rate = Matrix{Float32}(undef, len, wid)

    # Greetings
    println()
    println("===== Stacking and linear SBAS rates =====")

    # Read list of files
    paths = parse_file(intlist, "s")[1]
    nint = length(paths)

    # Stack
    for path in paths
        println("Stacking $path")
        date1, date2 = extract_dates(path)
        dt = Float32((date2 - date1).value)
        read_unw_igram!(raw, amp, psi, path)
        if dt < 0
            psi .*= Float32(-1.0)
            dt = -dt
        end
        calibrate!(psi, ref_row, ref_col)
        for (k, psi_k) in enumerate(psi)
            if psi_k != 0
                amp_k = amp[k]
                amp_sum[k] += amp_k
                psi_sum[k] += psi_k
                psidt_sum[k] += psi_k * dt
                dtsum_day[k] += dt
                dt2sum_day[k] += dt * dt
            end
        end
    end

    # Convert to deformation
    coef = Float32(wavelength / (4 * pi))
    amp_sum ./= nint
    psi_sum .*= coef                            # in cm

    # Stacking deformation rate [cm/year]
    dtsum_year = dtsum_day ./ Float32(365.25)   # in years
    for (k, dt) in enumerate(dtsum_year)
        if iszero(dt)
            stack_rate[k] = zero(Float32)
        else
            stack_rate[k] = psi_sum[k] / dt
        end
    end
    dirout = dirname(paths[1])
    path_out = joinpath(dirout, "stack_rate.un")
    write_unw_igram!(raw, path_out, amp_sum, stack_rate)

    # Linear SBAS deformation rate [cm/year]
    psidt_sum .*= coef                          # in cm * day
    for (k, dt2) in enumerate(dt2sum_day)
        if iszero(dt2)
            sbas_rate[k] = zero(Float32)
        else
            rate_per_day = psidt_sum[k] / dt2sum_day[k] # (cm*day)/day^2 -> cm/day
            sbas_rate[k] = rate_per_day * Float32(365.25)   # cm/year
        end
    end
    path_out = joinpath(dirout, "sbas_rate.un")
    write_unw_igram!(raw, path_out, amp_sum, sbas_rate)
end

"""
    stacking_mad(
        wid::Int,
        len::Int,
        ref_col::Int,
        ref_row::Int,
        intlist::String;
        wavelength::Real=5.55
    )

Stacking with pixel-wise outlier rejection of scenes with large atmospheric 
noise. The outlier detection follows Staniewicz (2020) formulation:
    ubar_k = 1/(N-1) sum(n=1, n=N-1, |u_{k,n}|)
    MAD(ubar) = median(|ubar-median(ubar)|)
    ubar_k > median(ubar) + 4*1.4826*MAD(ubar) is rejected

Computes the linear deformation rate [cm/year] using stacking as:
    v = lambda/(4*pi) * sum(psi)/sum(dt)

Also computes the linear deformation rate [cm/year] using linear SBAS as:
    v = lambda/(4*pi) * sum(psi*dt)/sum(dt^2)

# Positional Arguments
- `wid`: `Int` width of unwrapped interferograms (in pixels)
- `len`: `Int` length of unwrapped interferograms (in pixels)
- `ref_col`: `Int` column location of the reference pixel
- `ref_row`: `Int` row location of the reference pixel
- `intlist`: `String` path to the file containing the list of files

# Optional Arguments
- `wavelength`: `Real` wavelength of sensor (in cm, default is `5.55`)

# Returns
`stack_rate.un`: file of standard `unwrapped interferogram` format containing 
the average amplitude (band 1) and the stacking deformation rate (in cm/year, 
band 2).

`sbas_rate.un`: file of standard `unwrapped interferogram` format containing 
the average amplitude (band 1) and the linear-SBAS deformation rate (in 
cm/year, band 2). This is the OLS fit through the origin over the 
interferogram pairs.
"""
function stacking_mad(
    wid::Int,
    len::Int,
    ref_col::Int,
    ref_row::Int,
    intlist::String;
    sigma::Real=4.0,
    mode::Symbol=:coherent,
    wavelength::Real=5.55
)
    # Read list of files
    ints, data = metadata(wid, len, intlist)

    # Buffers
    raw = Matrix{Float32}(undef, 2 * wid, len)
    amp = Matrix{Float32}(undef, len, wid)
    psi = Matrix{Float32}(undef, len, wid)
    ubar_buf = Array{Float32}(undef, len, wid, data.nacq)
    abs_dev = Vector{Float32}(undef, data.nacq)
    isgood = BitArray(undef, len, wid, data.nacq)
    amp_sum = zeros(Float32, len, wid)
    psi_sum = zeros(Float32, len, wid)
    psidt_sum = zeros(Float32, len, wid)
    cnt_sum = zeros(Float32, len, wid)
    dtsum_day = zeros(Float32, len, wid)
    dt2sum_day = zeros(Float32, len, wid)
    median_buf = Vector{Float32}(undef, len * wid)

    # Greet
    println()
    println("===== Stacking and linear SBAS rates with atmospheric effects detection =====")

    # Common scene absolute phase
    println("Estimate atmospheric screen of each scene")
    for (k, scene) in enumerate(data.scenes)
        fill!(psi_sum, zero(Float32))
        fill!(cnt_sum, zero(Float32))
        for int in ints
            if (int.date1 == scene) || (int.date2 == scene)
                read_unw_igram!(raw, amp, psi, int.name)
                if mode === :incoherent                     # sum(abs)
                    calibrate_median!(psi, median_buf)
                    for (i, psi_i) in enumerate(psi)
                        if !iszero(psi_i)
                            psi_sum[i] += abs(psi_i)
                            cnt_sum[i] += one(Float32)
                        end
                    end
                elseif mode === :coherent                   # abs(sum)
                    if int.flip
                        psi .*= -one(Float32)
                    end
                    sgn = if int.idx1 == k
                        one(Float32)
                    else
                        -one(Float32)
                    end
                    calibrate!(psi, ref_row, ref_col)
                    for (i, psi_i) in enumerate(psi)
                        if !iszero(psi_i)
                            psi_sum[i] += psi_i * sgn
                            cnt_sum[i] += one(Float32)
                        end
                    end
                end
            end
        end
        ubar_k = view(ubar_buf, :, :, k)
        for (i, cnt_i) in enumerate(cnt_sum)
            if iszero(cnt_i)
                ubar_k[i] = zero(Float32)
            else
                ubar_k[i] = psi_sum[i] / cnt_i
            end
        end
        if mode === :coherent
            calibrate_median!(ubar_k, median_buf)
            ubar_k .= abs.(ubar_k)
        end
    end

    # MAD
    println("Find outliers")
    for col in 1:wid
        for row in 1:len
            ubar_vec = view(ubar_buf, row, col, :)
            med_ubar = median(ubar_vec)
            for (k, ubar_k) in enumerate(ubar_vec)
                abs_dev[k] = abs(ubar_k - med_ubar)
            end
            mad = median(abs_dev)
            max_ubar = Float32(med_ubar + sigma * 1.4826 * mad)
            for (k, ubar_k) in enumerate(ubar_vec)
                isgood[row, col, k] = ubar_k <= max_ubar
            end
        end
    end
    dir_mad = joinpath(data.dir, "scene_mad_scores")
    rm(dir_mad; force=true, recursive=true)
    mkdir(dir_mad)
    for (k, scene_k) in enumerate(data.scenes)
        ubar_k = view(ubar_buf, :, :, k)
        isgood_k = view(isgood, :, :, k)
        for (i, val) in enumerate(isgood_k)
            if !val
                amp[i] = one(Float32)
            else
                amp[i] = zero(Float32)
            end
        end
        path_out = joinpath(dir_mad, "$(scene_k).un")
        println("Outputing flagged pixels to $path_out")
        write_unw_igram!(raw, path_out, amp, ubar_k)
    end

    # Stacking with a switch
    fill!(psi_sum, zero(Float32))
    for int in ints

        println("Stacking $(int.name)")
        # Read interferogram
        read_unw_igram!(raw, amp, psi, int.name)
        idx1 = int.idx1
        idx2 = int.idx2
        dt = int.dt
        if int.flip
            psi .*= Float32(-1.0)
            dt = abs(dt)
        end
        calibrate!(psi, ref_row, ref_col)

        # Add to running sums if valid (check at each pixel)
        for col in 1:wid
            for row in 1:len
                psi_val = psi[row, col]
                if !iszero(psi_val)
                    amp_sum[row, col] += amp[row, col]
                    if isgood[row, col, idx1] && isgood[row, col, idx2]
                        psi_sum[row, col] += psi_val
                        psidt_sum[row, col] += psi_val * dt
                        dtsum_day[row, col] += dt
                        dt2sum_day[row, col] += dt * dt
                    end
                end
            end
        end
    end
    amp_sum ./= data.nint

    # Stacking deformation rate [cm/year]
    coef = Float32(wavelength / (4 * pi))
    psi_sum .*= coef                                # [cm]
    for (k, dt) in enumerate(dtsum_day)
        if iszero(dt)
            psi_sum[k] = zero(Float32)
        else
            psi_sum[k] *= Float32(365.25) / dt      # [cm/year]
        end
    end
    path_out = joinpath(data.dir, "stack_rate_mad.un")
    write_unw_igram!(raw, path_out, amp_sum, psi_sum)

    # Linear SBAS deformation rate [cm/year]
    psidt_sum .*= coef                              # [cm * day]
    for (k, dt2) in enumerate(dt2sum_day)
        if iszero(dt2)
            psidt_sum[k] = zero(Float32)
        else
            psidt_sum[k] *= Float32(365.25) / dt2   # [cm/year]
        end
    end
    path_out = joinpath(data.dir, "sbas_rate_mad.un")
    write_unw_igram!(raw, path_out, amp_sum, psidt_sum)
end

"""
Remove the median from an interferogram
"""
function calibrate_median!(
    img::AbstractMatrix{Float32},
    buffer::Vector{Float32}
)
    # Collect valid pixels
    cnt = 0
    for phi_i in img
        if !iszero(phi_i)
            cnt += 1
            buffer[cnt] = phi_i
        end
    end
    if iszero(cnt)
        return nothing
    end

    # Median of valid pixels
    med = median!(view(buffer, 1:cnt))

    # Calibrate and keep invalid pixels to zero
    for (i, phi_i) in enumerate(img)
        if !iszero(phi_i)
            img[i] = phi_i - med
        end
    end
    return nothing
end
