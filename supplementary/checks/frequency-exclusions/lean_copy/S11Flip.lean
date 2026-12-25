import S11Clamp
namespace HSign
-- sanity flip: a forged statement stated as true must be REJECTED
example : clampOK 1 sigM (scale 3 (one 10)) a5NINE a6NINE = true := by decide +kernel
end HSign
