"""
    common_scene_stack(
        wid::Int,
        len::Int,
        ref_col::Int,
        ref_row::Int,
        intlist::String;
        dtmax::Int=120,
        name_out::String="atmospheric_delays"
    )

Estimate atmospheric contributions using common scene stacking.

# Positional Arguments
- `wid`: `Int` width of the unwrapped interfergorams (in pixels)
- `len`: `Int` length of the unwrapped interferograms (in pixels)
- `intlist`: `String` path to the file containing the list of files

# Optional arguments
- `dtmax`: `Int` maximum temporal baseline for stacking (default is 60 days)
- `name_out`: `String` name of output file (default is "atmospheric_delays"

# Returns
1. List of the standard deviation of the common scene stacks
2. Write common scene stacks to disk as unwrapped interferogram
"""
function common_scene_stack(
    wid::Int,
    len::Int,
    ref_col::Int,
    ref_row::Int,
    intlist::String;
    dtmax::Int=120,
    name_out::String="atmospheric_delays"
)
    # Read list of files
    ints, data = metadata(wid, len, intlist)

    # Pre-allocate buffers
    raw = Matrix{Float32}(undef, 2 * wid, len)
    amp = Matrix{Float32}(undef, len, wid)
    psi = Matrix{Float32}(undef, len, wid)
    css = Matrix{Float32}(undef, len, wid)
    amp_sum = Matrix{Float32}(undef, len, wid)
    int_stds = zeros(Float32, data.nacq, data.nacq)
    date_strs = Vector{String}(undef, data.nacq)
    cnt = Matrix{Float32}(undef, len, wid)

    # Greetings
    println()
    println("===== Computing common scene stacks ======")

    # Create the output directory
    outputdir = joinpath(data.dir, "common_scene_stacks")
    if isdir(outputdir)
        rm(outputdir; recursive=true)
    end
    mkdir(outputdir)

    # Compute common scene stack
    css_list = Vector{Float32}(undef, data.nacq)
    paths = Vector{String}(undef, data.nacq)
    for (k, scene) in enumerate(data.scenes)

        # Reset
        fill!(css, Float32(0.0))
        fill!(amp_sum, Float32(0.0))
        fill!(cnt, Float32(0.0))

        # Running sum
        for int in ints
            if ((int.idx1 == k) || (int.idx2 == k)) && (int.dt <= dtmax)

                # Read data
                read_unw_igram!(raw, amp, psi, int.name)
                for (i, val) in enumerate(psi)
                    if !iszero(val)
                        cnt[i] += 1.0f0
                    end
                end
                calibrate!(psi, ref_row, ref_col)

                # Guard against flipped pairs
                if int.flip
                    psi .*= -1.0f0
                end

                # Add to stack
                amp_sum .+= amp
                if int.idx1 == k
                    css .+= psi
                else
                    css .-= psi
                end
            end
        end

        # Mean
        for (i, cnt_i) in enumerate(cnt)
            if iszero(cnt_i)
                amp_sum[i] = 0.0f0
                css[i] = 0.f0
            else
                amp_sum[i] /= cnt_i
                css[i] /= cnt_i
            end
        end

        # # Forward sum
        # fcnt = 0
        # for int in ints
        #     # Guard against flipped pairs
        #     if (int.idx2 != k) || (int.dt > dtmax)
        #         continue
        #     end
        #     fcnt += 1
        #     read_unw_igram!(raw, amp, psi, int.name)
        #     for k in eachindex(psi)
        #         if !iszero(psi[k])
        #             isvalid[k] += 1.0f0
        #         end
        #     end
        #     calibrate!(psi, ref_row, ref_col)
        #     if int.flip
        #         psi .*= Float32(-1.0)
        #     end
        #     css .-= psi
        #     amp_sum .+= amp
        # end
        #
        # # Backward sum
        # bcnt = 0
        # for int in ints
        #     # Guard against flipped pairs
        #     if (int.idx1 != k) || (int.dt > dtmax)
        #         continue
        #     end
        #     bcnt += 1
        #     read_unw_igram!(raw, amp, psi, int.name)
        #     calibrate!(psi, ref_row, ref_col)
        #     if int.flip
        #         psi .*= Float32(-1.0)
        #     end
        #     css .+= psi
        #     amp_sum .+= amp
        # end
        # if (fcnt + bcnt) > 0
        #     css ./= (fcnt + bcnt)
        #     amp_sum ./= (fcnt + bcnt)
        # else
        #     fill!(css, zero(Float32))
        #     fill!(amp_sum, zero(Float32))
        # end

        # Result
        date_str = Dates.format(scene, "yyyymmdd")
        date_strs[k] = date_str
        paths[k] = joinpath(outputdir, "$(date_str).un")
        write_unw_igram!(raw, paths[k], amp_sum, css)
        css_list[k] = std(css)
        println("$date_str => $(paths[k])")
    end

    # Standard deviation of interferograms
    for int in ints
        read_unw_igram!(raw, amp, psi, int.name)
        int_stds[int.idx1, int.idx2] = std(psi)
        int_stds[int.idx2, int.idx1] = std(psi)
    end

    # Write CSS estimates to file
    path_out = joinpath(data.dir, name_out)
    println("Writing to $path_out")
    open(path_out, "w") do io
        for (k, val) in enumerate(css_list)
            println(io, "$(paths[k]) $(val)")
        end
    end

    # Write interferograms std to CSV
    ints_std_out = joinpath(data.dir, "interferograms_sdev.csv")
    println("Writing interferograms standard deviations to $ints_std_out")
    open(ints_std_out, "w") do io
        # Header
        println(io, "scene, ", join(date_strs, ", "))
        # Matrix rows
        for i in 1:data.nacq
            print(io, date_strs[i])
            for j in 1:data.nacq
                print(io, ", ", int_stds[i, j])
            end
            println(io)
        end
    end

    # Summary of interferograms std
    sdev_summary = joinpath(data.dir, "interferograms_sdev_median.txt")
    open(sdev_summary, "w") do io
        for row in 1:data.nacq
            data = view(int_stds, row, :)
            result = median(x for x in data if !iszero(x))
            println(io, "$(date_strs[row]) $(result)")
        end
    end
    return path_out
end
