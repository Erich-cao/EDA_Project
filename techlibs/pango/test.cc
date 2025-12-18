RTLIL::Cell *addLut6D(Module *module,
                      const pool<SigBit> &cut, // 输入信号集合，<6
                      const RTLIL::SigBit &sig_z,    // 主输出
                      const RTLIL::SigBit &sig_z5)   // 次输出
{
    // ---  输入检查 ---
    log_assert(cut.size() <= I_dual && cut.size() >= 1);

    // ---  转 vector 并保持稳定顺序 ---
    vector<SigBit> vcut;

	for (auto bit : cut) { //遍历pool中的每个SigBit
		vcut.push_back(bit); //将SigBit添加到vector中
	}

    // ---  分别计算两个子逻辑的真值表 ---
    vector<bool> init_low  = GetCutInit(vcut, sig_z5); // 对应 I5=0 → Z5
    vector<bool> init_high = GetCutInit(vcut, sig_z);   // 对应 I5=1 → Z

	//复制为32位
 	// --- 若输入少于 5 个，则复制展开为 32 位 ---
    auto expand_to_32 = [](vector<bool> &init) {
        int cur_size = init.size();
        while (cur_size < 32) {
            init.insert(init.end(), init.begin(), init.end()); // 整体复制一遍
            cur_size *= 2;
        }
        if (cur_size > 32)
            init.resize(32); // 理论上不会>32，但防御性截断
    };

    expand_to_32(init_low);
    expand_to_32(init_high);

    log_assert(init_low.size() == 32);
    log_assert(init_high.size() == 32);

    // ---  拼接为 64-bit INIT ---
    vector<bool> init64;
    init64.insert(init64.end(), init_low.begin(), init_low.end());
    init64.insert(init64.end(), init_high.begin(), init_high.end());

    // ---  获取名称并添加cell ---
    Cell *drv = bit2driver.count(sig_z) ? bit2driver[sig_z] : nullptr;
    string new_name = string(drv->name.c_str()) + "_lut6d";
    Cell *cell = module->addCell(IdString(new_name), ID(GTP_LUT6D));

    // ---  设置参数与端口 ---
    cell->parameters[ID(INIT)] = RTLIL::Const(init64);

	// --- 准备输入信号 ---
    vector<SigBit> inputs;
    for (size_t i = 0; i < 5; i++) {
        if (i < vcut.size())
            inputs.push_back(vcut[i]);
        else
            inputs.push_back(RTLIL::SigBit(State::S0)); // 不足5个则补常量0
    }
    // 第6个输入固定为1
    inputs.push_back(RTLIL::SigBit(State::S1));

    for (size_t i = 0; i < 6; i++) {
        string pin = "\\I" + to_string(i);
        cell->setPort(IdString(pin), inputs[i]);
    }
    cell->setPort(ID(Z), sig_z);
    cell->setPort(ID(Z5), sig_z5);

    if (drv)
        cell->set_src_attribute(drv->get_src_attribute());

    return cell;
}