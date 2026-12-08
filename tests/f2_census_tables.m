import "tests/support/_support.m": shell_quote;

procedure test_f2_census_tables()
    script := GetCurrentDirectory() cat "/tests/support/_f2_census_tables.py";
    assert System("python3 -I " cat shell_quote(script)) eq 0;
end procedure;

test_f2_census_tables();
