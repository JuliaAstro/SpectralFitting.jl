using Test
using SpectralFitting
using SpectralFitting: Libz, SHA

mktempdir() do dir
    remote = mkdir(joinpath(dir, "remote"))
    root = mkdir(joinpath(dir, "local"))
    remote_url = "file://" * (Sys.iswindows() ? "/" : "") * replace(remote, '\\' => '/')

    content = "some model data"
    write(joinpath(remote, "plain.dat"), content)
    write(
        joinpath(remote, "packed.dat.gz"),
        read(Libz.ZlibDeflateInputStream(Vector{UInt8}(content); gzip = true)),
    )
    write(joinpath(remote, "broken.dat.gz"), "not a gzip file")

    checksum(name) = bytes2hex(open(SHA.sha256, joinpath(remote, name)))
    wrong = "0"^64

    # register `files` under a new model name, and try to download them into `root`
    function download(files...; kwargs...)
        model = gensym(:checksum_test)
        SpectralFitting.register_model_data(model, files...; root, kwargs...)
        return SpectralFitting.download_model_data(
            model;
            verbose = false,
            progress = false,
            model_source_url = remote_url,
        )
    end

    # a file with the wrong checksum must not look like it has been downloaded
    @test_throws "Checksum mismatch" download("plain.dat"; sha256 = [wrong])
    @test_throws "Checksum mismatch" download(("plain.dat", "tuple.dat"); sha256 = [wrong])
    # nor must one that fails to decompress
    @test_throws Exception download("broken.dat.gz"; sha256 = [checksum("broken.dat.gz")])
    @test isempty(readdir(root))

    # correct checksum, which for compressed files is that of the compressed file
    download("plain.dat"; sha256 = [checksum("plain.dat")])
    download("packed.dat.gz"; sha256 = [checksum("packed.dat.gz")])
    # no checksum
    download(("plain.dat", "unchecked.dat"))

    @test readdir(root) == ["packed.dat", "plain.dat", "unchecked.dat"]
    @test all(read(f, String) == content for f in readdir(root; join = true))

    # one checksum is needed per file
    @test_throws ArgumentError download("plain.dat", "packed.dat.gz"; sha256 = [wrong])
end
