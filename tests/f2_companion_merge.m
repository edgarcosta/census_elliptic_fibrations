import "tests/support/_support.m": shell_quote;

procedure test_companion_merge()
    script := GetCurrentDirectory() cat "/tests/support/_f2_companion_merge.py";
    assert System("python3 -I " cat shell_quote(script)) eq 0;
end procedure;

test_companion_merge();
