# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

const one_step_methods = (
    ClassicalRK4(), LawsonRK4(), LawsonBS32(), LawsonRK43(), LawsonCashKarp54(),
    LawsonDP54(), LawsonTsit54(), LawsonVerner(6), LawsonVerner(7), LawsonVerner(8),
    LawsonVerner(9), ETDHeun21(), ETDRK4(), Krogstad4(), HochbruckOstermann4())
const methods = (one_step_methods..., LawsonAdamsBashforth(3), LawsonAdamsBashforth(4),
                 map(Relaxation,one_step_methods)...)
