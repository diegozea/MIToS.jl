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
                # This is time consuming, but we need to ensure that downloadsifts and
                # and read_file with SIFTSCSV work as expected for all supported databases.
                for db in implemented_databases
                    # Test Download
                    csv_file = downloadsifts(db)
                    # Test Parsing
                    data = read_file(csv_file, SIFTSCSV)
                    @test isa(data, NamedTuple)
                    @test haskey(data, :colnames)
                    @test haskey(data, :table)
                    @test isa(data.colnames, Vector{Symbol})
                    @test isa(data.table, Matrix{String})
                    @test length(data.colnames) >= 3 # Ensure at least 3 columns are present
                    @test size(data.table, 2) == length(data.colnames) # Ensure columns match
                    if db === dbEnsembl
                        header =
                            "PDB,CHAIN,SP_PRIMARY,GENE_ID,TRANSCRIPT_ID," *
                            "TRANSLATION_ID,EXON_ID"
                        @test join(data.colnames, ',') == header
                        header_only = GZip.open(csv_file) do io
                            @test startswith(readline(io; keep = false), "#")
                            @test readline(io; keep = false) == header
                            eof(io) && return true

                            # Compare each row and catch any rows lost at the end.
                            @test all(
                                split(readline(io; keep = false), ',') == row for
                                row in eachrow(data.table)
                            )
                            @test eof(io)
                            return false
                        end
                        if header_only
                            # The 2026-12-13 SIFTS release has no Ensembl mappings.
                            @test isempty(data.table)
                            @test_broken size(data.table, 1) >= 5
                            continue
                        end
                    end
                    @test size(data.table, 1) >= 5
                end
            end
        end
    end
end
