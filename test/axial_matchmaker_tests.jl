@testset "Registry-backed axial matchmakers" begin
    registry = Nuclere.DataRegistry
    original = registry.DATA_PATH.path
    mktempdir() do dir
        try
            registry.set_data_path(dir)
            path = joinpath(dir, "hadronic_data.toml")
            table = """
                [meta]
                bibliography = "test table"
                [axial.sm]
                u = { coeff = 1.0 }
                d = { coeff = -1.0 }
                s = { coeff = -1.0 }
                [axial.quark]
                u = { coeff = 0.7, err = 0.02 }
                d = { coeff = -0.3, err = 0.04 }
                s = { coeff = -0.1 }
                """
            write(path, table)
            sm = Nuclere.AxialChargeSM()
            direct = Nuclere.AxialChargeDirect()
            @test sm.params == (Delta_u_p=0.7, Delta_d_p=-0.3, Delta_s_p=-0.1)
            @test sm.errors.Delta_s_p === direct.errors.Delta_s_p === nothing
            @test sm.bib == direct.bib == "test table"
            @test direct.errors == sm.errors
            @test direct.rules((CAu=0., CAd=1., CAs=0., Delta_u_p=0.8)) == (gA_p=-0.3, gA_n=0.8)

            write(path, replace(table, "0.7" => "0.9", "coeff = 1.0" => "coeff = 2.0"))
            changed = Nuclere.AxialChargeSM()
            @test changed.rules(changed.params).gA_p ≈ 2.2
            @test Nuclere.AxialChargeDirect().params.CAu == 2.0
            @test Nuclere.AxialChargeSM().params.Delta_u_p == 0.9
            @test Nuclere.AxialChargeDirect().rules((CAu=0., CAd=1., CAs=0.)).gA_n == 0.9
            rm(path)
            @test_throws ErrorException Nuclere.AxialChargeSM()
            @test_throws ErrorException Nuclere.AxialChargeDirect()
            @test direct.rules((CAu=1.0, CAd=0.0, CAs=0.0)) == (gA_p=0.7, gA_n=-0.3)
            @test sm.rules(sm.params).gA_p ≈ 1.1
            @test sm.rules(sm.params).gA_n ≈ -0.9
        finally
            registry.set_data_path(original)
        end
    end
end
