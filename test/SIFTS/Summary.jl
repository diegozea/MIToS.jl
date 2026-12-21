@testset "SIFTS Summary" begin

    implemented_databases =
        Set([dbUniProt, dbPfam, dbInterPro, dbSCOP, dbSCOP2, dbSCOP2B, dbCATH, dbEnsembl])

    unimplemented_databases = setdiff(Set(subtypes(DataBase)), implemented_databases)
    # i.e., all the DataBase subtypes that are not included in the implemented_databases

    @testset "URL generation" begin
        for db in unimplemented_databases
            @test_throws ErrorException MIToS.SIFTS._summary_url(db)
        end
        for db in implemented_databases
            url = MIToS.SIFTS._summary_url(db)
            @test startswith(url, "https://")
            @test endswith(url, ".csv.gz")
        end
    end

    @testset "Downloading and parsing" begin
        mktempdir() do dir
            cd(dir) do
                # Exercise the download and parser for each supported database.
                for db in implemented_databases
                    csv_file = try
                        downloadsifts(db)
                    catch err
                        # The EBI mirror can refuse or reset connections, or return 503.
                        err isa Downloads.RequestError &&
                        (err.code in (7, 56) || err.response.status == 503) || rethrow()
                        @warn "SIFTS summary unavailable" db exception = err
                        @test_skip downloadsifts(db)
                        continue
                    end
                    data = read_file(csv_file, SIFTSCSV)
                    @test isa(data, NamedTuple)
                    @test haskey(data, :colnames)
                    @test haskey(data, :table)
                    @test isa(data.colnames, Vector{Symbol})
                    @test isa(data.table, Matrix{String})
                    @test length(data.colnames) >= 3 # Ensure at least 3 columns are present
                    @test size(data.table, 2) == length(data.colnames) # Ensure columns match
                    if db === dbEnsembl && isempty(data.table)
                        # PDBe sometimes publishes only the release comment and header.
                        header =
                            "PDB,CHAIN,SP_PRIMARY,GENE_ID,TRANSCRIPT_ID," *
                            "TRANSLATION_ID,EXON_ID"
                        @test join(data.colnames, ',') == header
                        lines = GZip.open(readlines, csv_file)
                        @test startswith(first(lines), "#")
                        @test lines[2:end] == [header]
                    else
                        @test size(data.table, 1) >= 5
                    end
                end
            end
        end
    end
end
