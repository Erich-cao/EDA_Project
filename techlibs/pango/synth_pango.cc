/*
 *  yosys -- Yosys Open SYnthesis Suite
 *
 *  Copyright (C) 2025  Shenzhen Pango Microsystems Co., Ltd. <marketing@pangomicro.com>
 *
 *  Permission to use, copy, modify, and/or distribute this software for any
 *  purpose with or without fee is hereby granted, provided that the above
 *  copyright notice and this permission notice appear in all copies.
 *
 *  THE SOFTWARE IS PROVIDED "AS IS" AND THE AUTHOR DISCLAIMS ALL WARRANTIES
 *  WITH REGARD TO THIS SOFTWARE INCLUDING ALL IMPLIED WARRANTIES OF
 *  MERCHANTABILITY AND FITNESS. IN NO EVENT SHALL THE AUTHOR BE LIABLE FOR
 *  ANY SPECIAL, DIRECT, INDIRECT, OR CONSEQUENTIAL DAMAGES OR ANY DAMAGES
 *  WHATSOEVER RESULTING FROM LOSS OF USE, DATA OR PROFITS, WHETHER IN AN
 *  ACTION OF CONTRACT, NEGLIGENCE OR OTHER TORTIOUS ACTION, ARISING OUT OF
 *  OR IN CONNECTION WITH THE USE OR PERFORMANCE OF THIS SOFTWARE.
 *
 */

/*
Area flow based lut-mapper.
Implement of "Heuristics for Area Minimization in LUT-Based FPGA Technology Mapping".
*/

#include "kernel/celltypes.h"
#include "kernel/consteval.h"
#include "kernel/modtools.h"
#include "kernel/sigtools.h"
#include "kernel/yosys.h"
#include <queue>
#include <ranges>
#include <string.h>
#include <utility>

USING_YOSYS_NAMESPACE
using namespace std;
PRIVATE_NAMESPACE_BEGIN

// -----------------------
// global variables delare here

size_t MAX_CUT_SIZE_PRE_CELL = 200; //保存的最优切割数取为200，即P = 200
size_t MAX_INTERATIONS = 3;
const size_t LUT_SIZE = 6; // LUT6 的最大输入数
size_t I_single = 6;// I_single

size_t I_dual = 6;// I_dual 
size_t K_dual = 5; //K_dual
size_t I_sharing = 5; //I_sharing


dict<SigBit, pool<SigBit>> best_bit2cut; //储存cut_better，此处数据结构应该包含单输出切割和双输出两种结构
//conetolut映射的就是 best_bit2cut
size_t cur_interation = 0;
// using sigmap to get a unique name of each signal
SigMap sigmap;

// fast get reader or driver by sigbit
dict<SigBit, Cell *> bit2driver;
dict<SigBit, vector<Cell *>> bit2reader;
dict<Cell *, vector<SigBit>> cell2bits; // the first bit is output bits

dict<Cell *, float> cell2OptDepth;
dict<SigBit, float> bit2height;
dict<SigBit, float> bit2depth;
dict<SigBit, float> bit2af;
dict<SigBit, size_t> bit2fanout_est;
dict<Cell *, dict<pool<SigBit>, pool<Cell *>>> cell2K_single_cuts; // cell -> dict<cut, cone>

dict<Cell *, dict<pool<SigBit>, pool<Cell *>>> cell2K_dual_cuts; // cell -> dict<cut, cone>

dict<Cell *, Cell *> Cell2Cell_Matched; //Cell(root1) -> matched root (root1 -> root2)

dict<pool<Cell *>, pool<SigBit>> dual_cell2cuts;	//输入pair -> 输入信号

dict<Cell *, Cell *> best_Cell2Cell_Matched; //best Cell(root1) -> matched root (root1 -> root2)

dict<pool<Cell *>, pool<SigBit>> best_dual_cell2cuts;	//输入pair -> 输入信号

// 1) 避免与文件里已有 sigbit_less 重名：改名
static bool sigbit_less_cache(const RTLIL::SigBit &a, const RTLIL::SigBit &b)
{
    const char *an = a.wire ? a.wire->name.c_str() : "";
    const char *bn = b.wire ? b.wire->name.c_str() : "";
    int c = std::strcmp(an, bn);
    if (c != 0) return c < 0;
    return a.offset < b.offset;
}

// 2) 自定义 key：必须提供成员  hash_into(Hasher h) const  并返回 h
struct CutKey
{
    uint8_t n = 0;
    RTLIL::SigBit bits[6];

    bool operator==(const CutKey &o) const {
        if (n != o.n) return false;
        for (int i = 0; i < 6; i++)
            if (bits[i] != o.bits[i]) return false;
        return true;
    }

    [[nodiscard]] hashlib::Hasher hash_into(hashlib::Hasher h) const {
        h.eat((uint32_t)n);
        for (int i = 0; i < 6; i++) {
            // 只用 eat：指针/整型在 hash_ops 里都有默认支持 :contentReference[oaicite:3]{index=3}
            h.eat(bits[i].wire);
            h.eat((uint32_t)bits[i].offset);
        }
        return h;
    }
};

struct TTKey
{
    RTLIL::SigBit out;
    CutKey cut;

    bool operator==(const TTKey &o) const {
        return out == o.out && cut == o.cut;
    }

    [[nodiscard]] hashlib::Hasher hash_into(hashlib::Hasher h) const {
        h.eat(out.wire);
        h.eat((uint32_t)out.offset);
        h = cut.hash_into(h);
        return h;
    }
};

struct PackKey
{
    RTLIL::SigBit z;
    RTLIL::SigBit z5;
    CutKey cut;

    bool operator==(const PackKey &o) const {
        return z == o.z && z5 == o.z5 && cut == o.cut;
    }

    [[nodiscard]] hashlib::Hasher hash_into(hashlib::Hasher h) const {
        h.eat(z.wire);
        h.eat((uint32_t)z.offset);
        h.eat(z5.wire);
        h.eat((uint32_t)z5.offset);
        h = cut.hash_into(h);
        return h;
    }
};

struct PackKeyU
{
    RTLIL::SigBit a; // canonical min
    RTLIL::SigBit b; // canonical max
    CutKey cut;

    bool operator==(const PackKeyU &o) const {
        return a == o.a && b == o.b && cut == o.cut;
    }

    [[nodiscard]] hashlib::Hasher hash_into(hashlib::Hasher h) const {
        h.eat(a.wire); h.eat((uint32_t)a.offset);
        h.eat(b.wire); h.eat((uint32_t)b.offset);
        h = cut.hash_into(h);
        return h;
    }
};

struct PackInfo
{
    bool ok = false;

    // 最终确定的角色（消除“谁是Z谁是Z5”的麻烦）
    RTLIL::SigBit Z;
    RTLIL::SigBit Z5;

    // I0..I4 的顺序（与 INIT 对齐）
    RTLIL::SigBit x[5];

    // I5 连接（sel 或常量1）
    RTLIL::SigBit i5;

    // INIT[63:0]
    uint64_t init64 = 0;
};

static inline void canonical_pair(RTLIL::SigBit &a, RTLIL::SigBit &b)
{
    if (sigbit_less_cache(b, a))
        std::swap(a, b);
}

void SetPangoCellTypes(CellTypes *ct)
{
	ct->setup_type(ID(GTP_ADC_E2),
		       {ID(VA), ID(VAUX), ID(DCLK), ID(DADDR), ID(DEN), ID(SECEN), ID(DWE), ID(DI), ID(CONVST), ID(RST_N), ID(LOADSC_N)},
		       {ID(DO), ID(DRDY), ID(OVER_TEMP), ID(LOGIC_DONE_A), ID(LOGIC_DONE_B), ID(ADC_CLK_OUT), ID(DMODIFIED), ID(ALARM)}, false);
	ct->setup_type(ID(GTP_APM_E2), {ID(CIN),   ID(CPI),   ID(CXI),	ID(CXBI),  ID(X),	 ID(XB),	ID(Y),	      ID(Z),	   ID(MODEIN),
					ID(MODEY), ID(MODEZ), ID(CLK),	ID(CEX1),  ID(CEX2),	 ID(CEX3),	ID(CEXB),     ID(CEY1),	   ID(CEY2),
					ID(CEZ),   ID(CEM),   ID(CEP),	ID(CEPRE), ID(CEMODEIN), ID(CEMODEY),	ID(CEMODEZ),  ID(RSTX),	   ID(RSTXB),
					ID(RSTY),  ID(RSTZ),  ID(RSTM), ID(RSTP),  ID(RSTPRE),	 ID(RSTMODEIN), ID(RSTMODEY), ID(RSTMODEZ)},
		       {ID(COUT), ID(CPO), ID(CXO), ID(CXBO), ID(P)}, false);
	ct->setup_type(ID(GTP_BUF), {ID(I)}, {ID(Z)}, false);
	ct->setup_type(ID(GTP_CFGCLK), {ID(CLKIN), ID(CE_N)}, {}, false);
	ct->setup_type(ID(GTP_CLKBUFCE), {ID(CE), ID(CLKIN)}, {ID(CLKOUT)}, false);
	ct->setup_type(ID(GTP_CLKBUFG), {ID(CLKIN)}, {ID(CLKOUT)}, false);
	ct->setup_type(ID(GTP_CLKBUFGCE), {ID(CLKIN), ID(CE)}, {ID(CLKOUT)}, false);
	ct->setup_type(ID(GTP_CLKBUFGMUX), {ID(CLKIN0), ID(CLKIN1), ID(SEL)}, {ID(CLKOUT)}, false);
	ct->setup_type(ID(GTP_CLKBUFGMUX_E1), {ID(CLKIN0), ID(CLKIN1), ID(SEL), ID(EN)}, {ID(CLKOUT)}, false);
	ct->setup_type(ID(GTP_CLKBUFGMUX_E2), {ID(CLKIN0), ID(CLKIN1), ID(DETECT_CLK0), ID(DETECT_CLK1), ID(SEL)}, {ID(CLKOUT)}, false);
	ct->setup_type(ID(GTP_CLKBUFM), {ID(CLKIN)}, {ID(CLKOUT)}, false);
	ct->setup_type(ID(GTP_CLKBUFMCE), {ID(CLKIN), ID(CE)}, {ID(CLKOUT)}, false);
	ct->setup_type(ID(GTP_CLKBUFR), {ID(CLKIN)}, {ID(CLKOUT)}, false);
	ct->setup_type(ID(GTP_CLKBUFX), {ID(CLKIN)}, {ID(CLKOUT)}, false);
	ct->setup_type(ID(GTP_CLKBUFXCE), {ID(CLKIN), ID(CE)}, {ID(CLKOUT)}, false);
	ct->setup_type(ID(GTP_CLKPD), {ID(RST), ID(CLK_SAMPLE), ID(CLK_CTRL), ID(CLK_PHY), ID(DONE)}, {ID(FLAG_PD), ID(LOCK)}, false);
	ct->setup_type(ID(GTP_DDC_E2),
		       {ID(RST), ID(RST_TRAINING_N), ID(CLKA), ID(CLKB), ID(DQSI), ID(DQSIB), ID(DELAY_STEP0), ID(DELAY_STEP1), ID(DELAY_STEP2),
			ID(DELAY_STEP3), ID(DELAY_STEP4), ID(DQS_GATE_CTRL), ID(GATE_SEL), ID(CLK_GATE_CTRL), ID(CLKA_GATE)},
		       {ID(WCLK), ID(WCLK_DELAY), ID(DQSI_DELAY), ID(DQSIB_DELAY), ID(DGTS), ID(IFIFO_WADDR), ID(IFIFO_RADDR), ID(READ_VALID),
			ID(DQS_DRIFT), ID(DRIFT_DETECT_ERR), ID(DQS_DRIFT_STATUS), ID(DQS_SAMPLE)},
		       false);
	ct->setup_type(ID(GTP_DDC_E2_DFT),
		       {ID(RST), ID(RST_TRAINING_N), ID(CLKA), ID(CLKB), ID(DQSI), ID(DQSIB), ID(DELAY_STEP0), ID(DELAY_STEP1), ID(DELAY_STEP2),
			ID(DELAY_STEP3), ID(DELAY_STEP4), ID(DQS_GATE_CTRL), ID(GATE_SEL), ID(CLK_GATE_CTRL), ID(CLKA_GATE)},
		       {ID(WCLK), ID(WCLK_DELAY), ID(DQSI_DELAY), ID(DQSIB_DELAY), ID(DGTS), ID(IFIFO_WADDR), ID(IFIFO_RADDR), ID(READ_VALID),
			ID(DQS_DRIFT), ID(DRIFT_DETECT_ERR), ID(DQS_DRIFT_STATUS), ID(DQS_SAMPLE), ID(GATE_HIGHB), ID(GATE_HIGH_LATCHB)},
		       false);
	ct->setup_type(ID(GTP_DDC_E3),
		       {ID(RST), ID(RST_TRAINING_N), ID(CLKA), ID(CLKB), ID(DQSI), ID(DQSIB), ID(DELAY_STEP0), ID(DELAY_STEP1), ID(DELAY_STEP2),
			ID(DELAY_STEP3), ID(DELAY_STEP4), ID(DQS_GATE_CTRL), ID(GATE_SEL), ID(CLK_GATE_CTRL), ID(CLKA_GATE)},
		       {ID(WCLK), ID(WCLK_DELAY), ID(DQSI_DELAY), ID(DQSIB_DELAY), ID(DGTS), ID(IFIFO_WADDR), ID(IFIFO_RADDR), ID(READ_VALID),
			ID(DQS_DRIFT), ID(DRIFT_DETECT_ERR), ID(DQS_DRIFT_STATUS), ID(DQS_SAMPLE)},
		       false);
	ct->setup_type(ID(GTP_DFF), {ID(D), ID(CLK)}, {ID(Q)}, false);
	ct->setup_type(ID(GTP_DFF_C), {ID(D), ID(CLK), ID(C)}, {ID(Q)}, false);
	ct->setup_type(ID(GTP_DFF_CE), {ID(D), ID(CLK), ID(C), ID(CE)}, {ID(Q)}, false);
	ct->setup_type(ID(GTP_DFF_E), {ID(D), ID(CLK), ID(CE)}, {ID(Q)}, false);
	ct->setup_type(ID(GTP_DFF_P), {ID(D), ID(CLK), ID(P)}, {ID(Q)}, false);
	ct->setup_type(ID(GTP_DFF_PE), {ID(D), ID(CLK), ID(P), ID(CE)}, {ID(Q)}, false);
	ct->setup_type(ID(GTP_DFF_R), {ID(D), ID(CLK), ID(R)}, {ID(Q)}, false);
	ct->setup_type(ID(GTP_DFF_RE), {ID(D), ID(CLK), ID(R), ID(CE)}, {ID(Q)}, false);
	ct->setup_type(ID(GTP_DFF_S), {ID(D), ID(CLK), ID(S)}, {ID(Q)}, false);
	ct->setup_type(ID(GTP_DFF_SE), {ID(D), ID(CLK), ID(S), ID(CE)}, {ID(Q)}, false);
	ct->setup_type(ID(GTP_DLATCH), {ID(D), ID(G)}, {ID(Q)}, false);
	ct->setup_type(ID(GTP_DLATCH_C), {ID(D), ID(G), ID(C)}, {ID(Q)}, false);
	ct->setup_type(ID(GTP_DLATCH_CE), {ID(D), ID(G), ID(C), ID(GE)}, {ID(Q)}, false);
	ct->setup_type(ID(GTP_DLATCH_E), {ID(D), ID(G), ID(GE)}, {ID(Q)}, false);
	ct->setup_type(ID(GTP_DLATCH_P), {ID(D), ID(G), ID(P)}, {ID(Q)}, false);
	ct->setup_type(ID(GTP_DLATCH_PE), {ID(D), ID(G), ID(P), ID(GE)}, {ID(Q)}, false);
	ct->setup_type(ID(GTP_DLL_E2), {ID(CLKIN), ID(SYS_CLK), ID(PWD), ID(RST), ID(UPDATE_N)}, {ID(DELAY_STEP), ID(DELAY_STEP1), ID(LOCK)}, false);
	ct->setup_type(ID(GTP_DRM18K_E1),
		       {ID(DIA), ID(DIB), ID(ADDRA), ID(ADDRA_HOLD), ID(ADDRB), ID(ADDRB_HOLD), ID(BWEA), ID(BWEB), ID(CLKA), ID(CLKB), ID(CEA),
			ID(CEB), ID(WEA), ID(WEB), ID(ORCEA), ID(ORCEB), ID(RSTA), ID(RSTB)},
		       {ID(DOA), ID(DOB)}, false);
	ct->setup_type(ID(GTP_DRM36K_E1),
		       {ID(CINA),  ID(CINB),  ID(DIA),	ID(DIB),  ID(ADDRA),	      ID(ADDRA_HOLD),	 ID(ADDRB), ID(ADDRB_HOLD), ID(CSA),
			ID(CSB),   ID(BWEA),  ID(BWEB), ID(CLKA), ID(CLKB),	      ID(CEA),		 ID(CEB),   ID(WEA),	    ID(WEB),
			ID(ORCEA), ID(ORCEB), ID(RSTA), ID(RSTB), ID(INJECT_SBITERR), ID(INJECT_DBITERR)},
		       {ID(COUTA), ID(COUTB), ID(DOA), ID(DOB), ID(ECC_SBITERR), ID(ECC_DBITERR), ID(ECC_RDADDR), ID(ECC_PARITY)}, false);
	ct->setup_type(ID(GTP_EFUSECODE), {}, {ID(EFUSE_CODE)}, false);
	ct->setup_type(ID(GTP_FIFO18K_E1), {ID(DI), ID(WCLK), ID(RCLK), ID(WCE), ID(RCE), ID(ORCE), ID(RST)},
		       {ID(ALMOST_EMPTY), ID(ALMOST_FULL), ID(EMPTY), ID(FULL), ID(DO)}, false);
	ct->setup_type(ID(GTP_FIFO36K_E1), {ID(DI), ID(WCLK), ID(RCLK), ID(WCE), ID(RCE), ID(ORCE), ID(RST), ID(INJECT_SBITERR), ID(INJECT_DBITERR)},
		       {ID(ALMOST_EMPTY), ID(ALMOST_FULL), ID(EMPTY), ID(FULL), ID(DO), ID(ECC_SBITERR), ID(ECC_DBITERR)}, false);
	ct->setup_type(ID(GTP_GPLL), {ID(CLKIN1),      ID(CLKIN2),	ID(CLKFB),	 ID(CLKIN_SEL),	  ID(DPS_CLK),	   ID(DPS_EN),
				      ID(DPS_DIR),     ID(CLKOUT0_SYN), ID(CLKOUT1_SYN), ID(CLKOUT2_SYN), ID(CLKOUT3_SYN), ID(CLKOUT4_SYN),
				      ID(CLKOUT5_SYN), ID(CLKOUT6_SYN), ID(CLKOUTF_SYN), ID(PLL_PWD),	  ID(RST),	   ID(APB_CLK),
				      ID(APB_RST_N),   ID(APB_ADDR),	ID(APB_SEL),	 ID(APB_EN),	  ID(APB_WRITE),   ID(APB_WDATA)},
		       {ID(CLKOUT0), ID(CLKOUT0N), ID(CLKOUT1), ID(CLKOUT1N), ID(CLKOUT2), ID(CLKOUT2N), ID(CLKOUT3), ID(CLKOUT3N), ID(CLKOUT4),
			ID(CLKOUT5), ID(CLKOUT6), ID(CLKOUTF), ID(CLKOUTFN), ID(LOCK), ID(DPS_DONE), ID(APB_RDATA), ID(APB_READY)},
		       false);
	ct->setup_type(ID(GTP_GRS), {ID(GRS_N)}, {}, false);
	ct->setup_type(ID(GTP_HPIO_VREF), {ID(CODE_VREF0), ID(CODE_VREF1), ID(CODE_VREF2), ID(CODE_VREF3)}, {}, false);
	ct->setup_type(ID(GTP_HSSTHP_BUFDS), {ID(COM_POWERDOWN), ID(PAD_REFCLKP), ID(PAD_REFCLKN)}, {ID(REFCLK_OUTP), ID(PMA_REFCLK_TO_FABRIC)},
		       false);
	ct->setup_type(ID(GTP_HSSTHP_HPLL),
		       {ID(P_CFG_RST_HPLL),
			ID(P_CFG_CLK_HPLL),
			ID(P_CFG_PSEL_HPLL),
			ID(P_CFG_ENABLE_HPLL),
			ID(P_CFG_WRITE_HPLL),
			ID(P_CFG_ADDR_HPLL),
			ID(P_CFG_WDATA_HPLL),
			ID(P_HPLL_POWERDOWN),
			ID(P_HPLL_RST),
			ID(P_HPLL_LOCKDET_RST),
			ID(P_RES_CAL_RST),
			ID(P_TX_SYNC),
			ID(P_HPLL_DIV_SYNC),
			ID(P_REFCLK_DIV_SYNC),
			ID(P_HPLL_VCO_CALIB_EN),
			ID(P_RESCAL_I_CODE_I),
			ID(P_HPLL_DIV_CHANGE),
			ID(P_HPLL_REFCLK_I),
			ID(REFCLK_TO_TX_SYNC_I),
			ID(REFCLK_TO_REFCLK_SYNC_I),
			ID(REFCLK_TO_DIV_SYNC_I),
			ID(ANA_TX_SYNC_I),
			ID(ANA_HPLL_REFCLK_SYNC_I),
			ID(ANA_HPLL_DIV_SYNC_I),
			ID(P_PLL_REFCLK6_I),
			ID(REFCLK0),
			ID(REFCLK1),
			ID(REFCLK0_FROM_UPPER_HSST),
			ID(REFCLK1_FROM_UPPER_HSST),
			ID(REFCLK0_FROM_LOWER_HSST),
			ID(REFCLK1_FROM_LOWER_HSST),
			ID(REFCLK_FROM_FABRIC),
			ID(TX_SYNC_FROM_UPPER_HSST),
			ID(TX_SYNC_FROM_LOWER_HSST),
			ID(REFCLK_SYNC_FROM_UPPER_HSST),
			ID(REFCLK_SYNC_FROM_LOWER_HSST),
			ID(DIV_SYNC_FROM_UPPER_HSST),
			ID(DIV_SYNC_FROM_LOWER_HSST)},
		       {ID(P_CFG_READY_HPLL),
			ID(P_CFG_RDATA_HPLL),
			ID(P_CFG_INT_HPLL),
			ID(P_RES_CAL_CODE_FABRIC),
			ID(P_HPLL_READY),
			ID(PMA_HPLL_READY_O),
			ID(PMA_HPLL_REFCLK_O),
			ID(PMA_TX_SYNC_HPLL_O),
			ID(PMA_HPLL_CK0),
			ID(PMA_HPLL_CK90),
			ID(PMA_HPLL_CK180),
			ID(PMA_HPLL_CK270),
			ID(TX_SYNC_REFSYNC_O),
			ID(REFCLK_SYNC_REFSYNC_O),
			ID(DIV_SYNC_REFSYNC_O),
			ID(LPLL_REFCKOUT_CH0),
			ID(LPLL_REFCKOUT_CH1),
			ID(LPLL_REFCKOUT_CH2),
			ID(LPLL_REFCKOUT_CH3),
			ID(REFCLK0_FOR_UPPER_HSST),
			ID(REFCLK1_FOR_UPPER_HSST),
			ID(REFCLK0_FOR_LOWER_HSST),
			ID(REFCLK1_FOR_LOWER_HSST),
			ID(TX_SYNC_FOR_UPPER_HSST),
			ID(TX_SYNC_FOR_LOWER_HSST),
			ID(ANA_TX_SYNC_O),
			ID(REFCLK_SYNC_FOR_UPPER_HSST),
			ID(REFCLK_SYNC_FOR_LOWER_HSST),
			ID(DIV_SYNC_FOR_UPPER_HSST),
			ID(DIV_SYNC_FOR_LOWER_HSST)},
		       false);
	ct->setup_type(ID(GTP_HSSTHP_HPLL_DFT),
		       {ID(P_CFG_RST_HPLL),
			ID(P_CFG_CLK_HPLL),
			ID(P_CFG_PSEL_HPLL),
			ID(P_CFG_ENABLE_HPLL),
			ID(P_CFG_WRITE_HPLL),
			ID(P_CFG_ADDR_HPLL),
			ID(P_CFG_WDATA_HPLL),
			ID(P_HPLL_POWERDOWN),
			ID(P_HPLL_RST),
			ID(P_HPLL_LOCKDET_RST),
			ID(P_RES_CAL_RST),
			ID(P_TX_SYNC),
			ID(P_HPLL_DIV_SYNC),
			ID(P_REFCLK_DIV_SYNC),
			ID(P_HPLL_VCO_CALIB_EN),
			ID(P_RESCAL_I_CODE_I),
			ID(P_HPLL_DIV_CHANGE),
			ID(P_HPLL_REFCLK_I),
			ID(REFCLK_TO_TX_SYNC_I),
			ID(REFCLK_TO_REFCLK_SYNC_I),
			ID(REFCLK_TO_DIV_SYNC_I),
			ID(ANA_TX_SYNC_I),
			ID(ANA_HPLL_REFCLK_SYNC_I),
			ID(ANA_HPLL_DIV_SYNC_I),
			ID(P_PLL_REFCLK6_I),
			ID(REFCLK0),
			ID(REFCLK1),
			ID(REFCLK0_FROM_UPPER_HSST),
			ID(REFCLK1_FROM_UPPER_HSST),
			ID(REFCLK0_FROM_LOWER_HSST),
			ID(REFCLK1_FROM_LOWER_HSST),
			ID(REFCLK_FROM_FABRIC),
			ID(TX_SYNC_FROM_UPPER_HSST),
			ID(TX_SYNC_FROM_LOWER_HSST),
			ID(REFCLK_SYNC_FROM_UPPER_HSST),
			ID(REFCLK_SYNC_FROM_LOWER_HSST),
			ID(DIV_SYNC_FROM_UPPER_HSST),
			ID(DIV_SYNC_FROM_LOWER_HSST),
			ID(P_TEST_SE_N),
			ID(P_TEST_MODE_N),
			ID(P_TEST_RSTN),
			ID(P_TEST_SI0),
			ID(P_TEST_SI1),
			ID(P_FOR_PMA_TEST_MODE_N),
			ID(P_FOR_PMA_TEST_SE_N),
			ID(P_FOR_PMA_TEST_CLK),
			ID(P_FOR_PMA_TEST_RSTN),
			ID(P_FOR_PMA_TEST_SI)},
		       {ID(P_CFG_READY_HPLL),
			ID(P_CFG_RDATA_HPLL),
			ID(P_CFG_INT_HPLL),
			ID(P_RES_CAL_CODE_FABRIC),
			ID(P_HPLL_READY),
			ID(PMA_HPLL_READY_O),
			ID(PMA_HPLL_REFCLK_O),
			ID(PMA_TX_SYNC_HPLL_O),
			ID(PMA_HPLL_CK0),
			ID(PMA_HPLL_CK90),
			ID(PMA_HPLL_CK180),
			ID(PMA_HPLL_CK270),
			ID(TX_SYNC_REFSYNC_O),
			ID(REFCLK_SYNC_REFSYNC_O),
			ID(DIV_SYNC_REFSYNC_O),
			ID(LPLL_REFCKOUT_CH0),
			ID(LPLL_REFCKOUT_CH1),
			ID(LPLL_REFCKOUT_CH2),
			ID(LPLL_REFCKOUT_CH3),
			ID(REFCLK0_FOR_UPPER_HSST),
			ID(REFCLK1_FOR_UPPER_HSST),
			ID(REFCLK0_FOR_LOWER_HSST),
			ID(REFCLK1_FOR_LOWER_HSST),
			ID(TX_SYNC_FOR_UPPER_HSST),
			ID(TX_SYNC_FOR_LOWER_HSST),
			ID(ANA_TX_SYNC_O),
			ID(REFCLK_SYNC_FOR_UPPER_HSST),
			ID(REFCLK_SYNC_FOR_LOWER_HSST),
			ID(DIV_SYNC_FOR_UPPER_HSST),
			ID(DIV_SYNC_FOR_LOWER_HSST),
			ID(P_TEST_SO0),
			ID(P_TEST_SO1),
			ID(P_FOR_PMA_TEST_SO)},
		       false);
	ct->setup_type(ID(GTP_HSSTHP_HPLL_t),
		       {ID(P_CFG_RST_HPLL),
			ID(P_CFG_CLK_HPLL),
			ID(P_CFG_PSEL_HPLL),
			ID(P_CFG_ENABLE_HPLL),
			ID(P_CFG_WRITE_HPLL),
			ID(P_CFG_ADDR_HPLL),
			ID(P_CFG_WDATA_HPLL),
			ID(P_COM_POWERDOWN),
			ID(P_HPLL_POWERDOWN),
			ID(P_HPLL_RST),
			ID(P_HPLL_LOCKDET_RST),
			ID(P_RES_CAL_RST),
			ID(P_TX_SYNC),
			ID(P_TX_RATE_CHANGE_ON_0),
			ID(P_TX_RATE_CHANGE_ON_1),
			ID(P_HPLL_DIV_SYNC),
			ID(P_REFCLK_DIV_SYNC),
			ID(P_HPLL_VCO_CALIB_EN),
			ID(P_RESCAL_I_CODE_I),
			ID(P_HPLL_REF_CLK),
			ID(P_HPLL_DIV_CHANGE),
			ID(P_FROM_LOWER_HSST_BUS),
			ID(P_FROM_UPPER_HSST_BUS),
			ID(PAD_REFCLKN_0),
			ID(PAD_REFCLKP_0),
			ID(PAD_REFCLKN_1),
			ID(PAD_REFCLKP_1)},
		       {ID(P_CFG_READY_HPLL),
			ID(P_CFG_RDATA_HPLL),
			ID(P_CFG_INT_HPLL),
			ID(P_RES_CAL_CODE_FABRIC),
			ID(P_REFCK2CORE_0),
			ID(P_REFCK2CORE_1),
			ID(P_HPLL_READY),
			ID(PMA_HPLL_READY_LEFT),
			ID(PMA_HPLL_READY_RIGHT),
			ID(PMA_HPLL_REFCLK_LEFT),
			ID(PMA_HPLL_REFCLK_RIGHT),
			ID(PMA_LPLL_REFCKOUT_CH0),
			ID(PMA_LPLL_REFCKOUT_CH1),
			ID(PMA_LPLL_REFCKOUT_CH2),
			ID(PMA_LPLL_REFCKOUT_CH3),
			ID(PMA_RES_CAL_LEFT),
			ID(PMA_RES_CAL_RIGHT),
			ID(PMA_TX_RATE_CHANGE_ON0_LEFT),
			ID(PMA_TX_RATE_CHANGE_ON0_RIGHT),
			ID(PMA_TX_RATE_CHANGE_ON1_LEFT),
			ID(PMA_TX_RATE_CHANGE_ON1_RIGHT),
			ID(PMA_TX_SYNC_HPLL_LEFT),
			ID(PMA_TX_SYNC_HPLL_RIGHT),
			ID(PMA_TX_SYNC_LEFT),
			ID(PMA_TX_SYNC_RIGHT),
			ID(PMA_HPLL_CK0_CH0),
			ID(PMA_HPLL_CK0_CH1),
			ID(PMA_HPLL_CK0_CH2),
			ID(PMA_HPLL_CK0_CH3),
			ID(PMA_HPLL_CK90_CH0),
			ID(PMA_HPLL_CK90_CH1),
			ID(PMA_HPLL_CK90_CH2),
			ID(PMA_HPLL_CK90_CH3),
			ID(PMA_HPLL_CK180_CH0),
			ID(PMA_HPLL_CK180_CH1),
			ID(PMA_HPLL_CK180_CH2),
			ID(PMA_HPLL_CK180_CH3),
			ID(PMA_HPLL_CK270_CH0),
			ID(PMA_HPLL_CK270_CH1),
			ID(PMA_HPLL_CK270_CH2),
			ID(PMA_HPLL_CK270_CH3),
			ID(P_FOR_LOWER_HSST_BUS),
			ID(P_FOR_UPPER_HSST_BUS)},
		       false);
	ct->setup_type(ID(GTP_HSSTHP_LANE),
		       {ID(P_RX_CLK_FR_CORE),
			ID(P_RCLK2_FR_CORE),
			ID(P_TX_CLK_FR_CORE),
			ID(P_TCLK2_FR_CORE),
			ID(P_PCS_RX_RST),
			ID(P_PCS_TX_RST),
			ID(P_EXT_BRIDGE_PCS_RST),
			ID(P_CFG_RST),
			ID(P_CFG_CLK),
			ID(P_CFG_PSEL),
			ID(P_CFG_ENABLE),
			ID(P_CFG_WRITE),
			ID(P_CFG_ADDR),
			ID(P_CFG_WDATA),
			ID(LANE_CIN_BUS_FORWARD),
			ID(LANE_CIN_BUS_BACKWARD),
			ID(P_TDATA),
			ID(P_PCIE_EI_H),
			ID(P_PCIE_EI_L),
			ID(P_TX_DEEMP),
			ID(P_TX_DEEMP_POST_SEL),
			ID(P_BLK_ALIGN_CTRL),
			ID(P_TX_ENC_TYPE),
			ID(P_RX_DEC_TYPE),
			ID(P_PCS_BIT_SLIP),
			ID(P_PCS_WORD_ALIGN_EN),
			ID(P_RX_POLARITY_INVERT),
			ID(P_PCS_MCB_EXT_EN),
			ID(P_PCS_NEAREND_LOOP),
			ID(P_PCS_FAREND_LOOP),
			ID(P_PMA_NEAREND_PLOOP),
			ID(P_PMA_NEAREND_SLOOP),
			ID(P_PMA_FAREND_PLOOP),
			ID(P_PCS_PRBS_EN),
			ID(P_LANE_POWERDOWN),
			ID(P_LANE_RST),
			ID(P_RX_LANE_POWERDOWN),
			ID(P_RX_PMA_RST),
			ID(P_RX_CDR_RST),
			ID(P_RX_CLKPATH_RST),
			ID(P_RX_DFE_RST),
			ID(P_RX_LEQ_RST),
			ID(P_RX_SLIDING_RST),
			ID(P_RX_DFE_EN),
			ID(P_RX_T1_EN),
			ID(P_RX_CDRX_EN),
			ID(P_RX_T1_DFE_EN),
			ID(P_RX_T2_DFE_EN),
			ID(P_RX_T3_DFE_EN),
			ID(P_RX_T4_DFE_EN),
			ID(P_RX_T5_DFE_EN),
			ID(P_RX_T6_DFE_EN),
			ID(P_RX_SLIDING_EN),
			ID(P_RX_EYE_RST),
			ID(P_RX_EYE_EN),
			ID(P_RX_EYE_TAP),
			ID(P_RX_PIC_EYE),
			ID(P_RX_PIC_FASTLOCK),
			ID(P_RX_PIC_FASTLOCK_STROBE),
			ID(P_EM_RD_TRIGGER),
			ID(P_EM_MODE_CTRL),
			ID(P_RX_CTLE_DCCAL_RST),
			ID(P_RX_SLICER_DCCAL_RST),
			ID(P_RX_SLICER_DCCAL_EN),
			ID(P_RX_CTLE_DCCAL_EN),
			ID(P_RX_SLIP_RST),
			ID(P_RX_SLIP_EN),
			ID(P_LPLL_POWERDOWN),
			ID(P_LPLL_RST),
			ID(P_LPLL_LOCKDET_RST),
			ID(P_TX_LS_DATA),
			ID(P_TX_BEACON_EN),
			ID(P_TX_SWING),
			ID(P_TX_RXDET_REQ),
			ID(P_TX_RATE),
			ID(P_TX_BUSWIDTH),
			ID(P_TX_FREERUN_BUSWIDTH),
			ID(P_TX_MARGIN),
			ID(P_TX_PMA_RST),
			ID(P_TX_LANE_POWERDOWN),
			ID(P_TX_PIC_EN),
			ID(P_RX_RATE),
			ID(P_RX_BUSWIDTH),
			ID(P_RX_HIGHZ),
			ID(P_CIM_CLK_ALIGNER_RX),
			ID(P_CIM_CLK_ALIGNER_TX),
			ID(P_ALIGN_MODE_VALID_RX),
			ID(P_ALIGN_MODE_RX),
			ID(P_ALIGN_MODE_VALID_TX),
			ID(P_ALIGN_MODE_TX),
			ID(PMA_HPLL_CK0),
			ID(PMA_HPLL_CK90),
			ID(PMA_HPLL_CK180),
			ID(PMA_HPLL_CK270),
			ID(PMA_HPLL_READY_IN),
			ID(PMA_HPLL_REFCLK_IN),
			ID(PMA_TX_SYNC_HPLL_IN),
			ID(P_LPLL_REFCLK_IN),
			ID(P_TX_RATE_CHANGE_ON_0),
			ID(P_TX_RATE_CHANGE_ON_1),
			ID(P_TX_SYNC),
			ID(P_RX_SDN),
			ID(P_RX_SDP)},
		       {ID(P_CFG_READY),
			ID(P_CFG_RDATA),
			ID(P_CFG_INT),
			ID(LANE_COUT_BUS_FORWARD),
			ID(LANE_COUT_BUS_BACKWARD),
			ID(P_RX_PRBS_ERROR),
			ID(P_PCS_RX_MCB_STATUS),
			ID(P_PCS_LSM_SYNCED),
			ID(P_RDATA),
			ID(P_RXDVLD),
			ID(P_RXDVLD_H),
			ID(P_RXSTATUS),
			ID(P_EM_ERROR_CNT),
			ID(P_LPLL_READY),
			ID(P_RX_SIGDET_STATUS),
			ID(P_RX_SATA_COMINIT),
			ID(P_RX_SATA_COMWAKE),
			ID(P_RX_LS_DATA),
			ID(P_RX_READY),
			ID(P_TEST_STATUS),
			ID(P_TX_RXDET_STATUS),
			ID(P_RCLK2FABRIC),
			ID(P_TCLK2FABRIC),
			ID(P_CA_ALIGN_RX),
			ID(P_CA_ALIGN_TX),
			ID(P_TX_SDN),
			ID(P_TX_SDP)},
		       false);
	ct->setup_type(ID(GTP_HSSTHP_LANE_DFT),
		       {ID(P_RX_CLK_FR_CORE),
			ID(P_RCLK2_FR_CORE),
			ID(P_TX_CLK_FR_CORE),
			ID(P_TCLK2_FR_CORE),
			ID(P_PCS_RX_RST),
			ID(P_PCS_TX_RST),
			ID(P_EXT_BRIDGE_PCS_RST),
			ID(P_CFG_RST),
			ID(P_CFG_CLK),
			ID(P_CFG_PSEL),
			ID(P_CFG_ENABLE),
			ID(P_CFG_WRITE),
			ID(P_CFG_ADDR),
			ID(P_CFG_WDATA),
			ID(LANE_CIN_BUS_FORWARD),
			ID(LANE_CIN_BUS_BACKWARD),
			ID(P_TDATA),
			ID(P_PCIE_EI_H),
			ID(P_PCIE_EI_L),
			ID(P_TX_DEEMP),
			ID(P_TX_DEEMP_POST_SEL),
			ID(P_BLK_ALIGN_CTRL),
			ID(P_TX_ENC_TYPE),
			ID(P_RX_DEC_TYPE),
			ID(P_PCS_BIT_SLIP),
			ID(P_PCS_WORD_ALIGN_EN),
			ID(P_RX_POLARITY_INVERT),
			ID(P_PCS_MCB_EXT_EN),
			ID(P_PCS_NEAREND_LOOP),
			ID(P_PCS_FAREND_LOOP),
			ID(P_PMA_NEAREND_PLOOP),
			ID(P_PMA_NEAREND_SLOOP),
			ID(P_PMA_FAREND_PLOOP),
			ID(P_PCS_PRBS_EN),
			ID(P_LANE_POWERDOWN),
			ID(P_LANE_RST),
			ID(P_RX_LANE_POWERDOWN),
			ID(P_RX_PMA_RST),
			ID(P_RX_CDR_RST),
			ID(P_RX_CLKPATH_RST),
			ID(P_RX_DFE_RST),
			ID(P_RX_LEQ_RST),
			ID(P_RX_SLIDING_RST),
			ID(P_RX_DFE_EN),
			ID(P_RX_T1_EN),
			ID(P_RX_CDRX_EN),
			ID(P_RX_T1_DFE_EN),
			ID(P_RX_T2_DFE_EN),
			ID(P_RX_T3_DFE_EN),
			ID(P_RX_T4_DFE_EN),
			ID(P_RX_T5_DFE_EN),
			ID(P_RX_T6_DFE_EN),
			ID(P_RX_SLIDING_EN),
			ID(P_RX_EYE_RST),
			ID(P_RX_EYE_EN),
			ID(P_RX_EYE_TAP),
			ID(P_RX_PIC_EYE),
			ID(P_RX_PIC_FASTLOCK),
			ID(P_RX_PIC_FASTLOCK_STROBE),
			ID(P_EM_RD_TRIGGER),
			ID(P_EM_MODE_CTRL),
			ID(P_RX_CTLE_DCCAL_RST),
			ID(P_RX_SLICER_DCCAL_RST),
			ID(P_RX_SLICER_DCCAL_EN),
			ID(P_RX_CTLE_DCCAL_EN),
			ID(P_RX_SLIP_RST),
			ID(P_RX_SLIP_EN),
			ID(P_LPLL_POWERDOWN),
			ID(P_LPLL_RST),
			ID(P_LPLL_LOCKDET_RST),
			ID(P_TX_LS_DATA),
			ID(P_TX_BEACON_EN),
			ID(P_TX_SWING),
			ID(P_TX_RXDET_REQ),
			ID(P_TX_RATE),
			ID(P_TX_BUSWIDTH),
			ID(P_TX_FREERUN_BUSWIDTH),
			ID(P_TX_MARGIN),
			ID(P_TX_PMA_RST),
			ID(P_TX_LANE_POWERDOWN),
			ID(P_TX_PIC_EN),
			ID(P_RX_RATE),
			ID(P_RX_BUSWIDTH),
			ID(P_RX_HIGHZ),
			ID(P_CIM_CLK_ALIGNER_RX),
			ID(P_CIM_CLK_ALIGNER_TX),
			ID(P_ALIGN_MODE_VALID_RX),
			ID(P_ALIGN_MODE_RX),
			ID(P_ALIGN_MODE_VALID_TX),
			ID(P_ALIGN_MODE_TX),
			ID(PMA_HPLL_CK0),
			ID(PMA_HPLL_CK90),
			ID(PMA_HPLL_CK180),
			ID(PMA_HPLL_CK270),
			ID(PMA_HPLL_READY_IN),
			ID(PMA_HPLL_REFCLK_IN),
			ID(PMA_TX_SYNC_HPLL_IN),
			ID(P_LPLL_REFCLK_IN),
			ID(P_TX_RATE_CHANGE_ON_0),
			ID(P_TX_RATE_CHANGE_ON_1),
			ID(P_TX_SYNC),
			ID(P_RX_SDN),
			ID(P_RX_SDP),
			ID(P_TEST_SE_N),
			ID(P_TEST_MODE_N),
			ID(P_TEST_RSTN),
			ID(P_TEST_SI0),
			ID(P_TEST_SI1),
			ID(P_TEST_SI2),
			ID(P_TEST_SI3),
			ID(P_TEST_SI4),
			ID(P_FOR_PMA_TEST_MODE_N),
			ID(P_FOR_PMA_TEST_SE_N),
			ID(P_FOR_PMA_TEST_CLK),
			ID(P_FOR_PMA_TEST_RSTN),
			ID(P_FOR_PMA_TEST_SI)},
		       {ID(P_CFG_READY),
			ID(P_CFG_RDATA),
			ID(P_CFG_INT),
			ID(LANE_COUT_BUS_FORWARD),
			ID(LANE_COUT_BUS_BACKWARD),
			ID(P_RX_PRBS_ERROR),
			ID(P_PCS_RX_MCB_STATUS),
			ID(P_PCS_LSM_SYNCED),
			ID(P_RDATA),
			ID(P_RXDVLD),
			ID(P_RXDVLD_H),
			ID(P_RXSTATUS),
			ID(P_EM_ERROR_CNT),
			ID(P_LPLL_READY),
			ID(P_RX_SIGDET_STATUS),
			ID(P_RX_SATA_COMINIT),
			ID(P_RX_SATA_COMWAKE),
			ID(P_RX_LS_DATA),
			ID(P_RX_READY),
			ID(P_TEST_STATUS),
			ID(P_TX_RXDET_STATUS),
			ID(P_RCLK2FABRIC),
			ID(P_TCLK2FABRIC),
			ID(P_CA_ALIGN_RX),
			ID(P_CA_ALIGN_TX),
			ID(P_TX_SDN),
			ID(P_TX_SDP),
			ID(P_TEST_SO0),
			ID(P_TEST_SO1),
			ID(P_TEST_SO2),
			ID(P_TEST_SO3),
			ID(P_TEST_SO4),
			ID(P_FOR_PMA_TEST_SO)},
		       false);
	ct->setup_type(ID(GTP_HSSTHP_LANE_E1),
		       {ID(P_RX_CLK_FR_CORE),
			ID(P_RCLK2_FR_CORE),
			ID(P_TX_CLK_FR_CORE),
			ID(P_TCLK2_FR_CORE),
			ID(P_PCS_RX_RST),
			ID(P_PCS_TX_RST),
			ID(P_EXT_BRIDGE_PCS_RST),
			ID(P_CFG_RST),
			ID(P_CFG_CLK),
			ID(P_CFG_PSEL),
			ID(P_CFG_ENABLE),
			ID(P_CFG_WRITE),
			ID(P_CFG_ADDR),
			ID(P_CFG_WDATA),
			ID(LANE_CIN_BUS_FORWARD),
			ID(LANE_CIN_BUS_BACKWARD),
			ID(P_TDATA),
			ID(P_PCIE_EI_H),
			ID(P_PCIE_EI_L),
			ID(P_TX_DEEMP),
			ID(P_TX_DEEMP_POST_SEL),
			ID(P_BLK_ALIGN_CTRL),
			ID(P_TX_ENC_TYPE),
			ID(P_RX_DEC_TYPE),
			ID(P_PCS_BIT_SLIP),
			ID(P_PCS_WORD_ALIGN_EN),
			ID(P_RX_POLARITY_INVERT),
			ID(P_PCS_MCB_EXT_EN),
			ID(P_PCS_NEAREND_LOOP),
			ID(P_PCS_FAREND_LOOP),
			ID(P_PMA_NEAREND_PLOOP),
			ID(P_PMA_NEAREND_SLOOP),
			ID(P_PMA_FAREND_PLOOP),
			ID(P_PCS_PRBS_EN),
			ID(P_LANE_POWERDOWN),
			ID(P_LANE_RST),
			ID(P_RX_LANE_POWERDOWN),
			ID(P_RX_PMA_RST),
			ID(P_RX_CDR_RST),
			ID(P_RX_CLKPATH_RST),
			ID(P_RX_DFE_RST),
			ID(P_RX_LEQ_RST),
			ID(P_RX_SLIDING_RST),
			ID(P_RX_DFE_EN),
			ID(P_RX_T1_EN),
			ID(P_RX_CDRX_EN),
			ID(P_RX_T1_DFE_EN),
			ID(P_RX_T2_DFE_EN),
			ID(P_RX_T3_DFE_EN),
			ID(P_RX_T4_DFE_EN),
			ID(P_RX_T5_DFE_EN),
			ID(P_RX_T6_DFE_EN),
			ID(P_RX_SLIDING_EN),
			ID(P_RX_EYE_RST),
			ID(P_RX_EYE_EN),
			ID(P_RX_EYE_TAP),
			ID(P_RX_PIC_EYE),
			ID(P_RX_PIC_FASTLOCK),
			ID(P_RX_PIC_FASTLOCK_STROBE),
			ID(P_EM_RD_TRIGGER),
			ID(P_EM_MODE_CTRL),
			ID(P_RX_CTLE_DCCAL_RST),
			ID(P_RX_SLICER_DCCAL_RST),
			ID(P_RX_SLICER_DCCAL_EN),
			ID(P_RX_CTLE_DCCAL_EN),
			ID(P_RX_SLIP_RST),
			ID(P_RX_SLIP_EN),
			ID(P_LPLL_POWERDOWN),
			ID(P_LPLL_RST),
			ID(P_LPLL_LOCKDET_RST),
			ID(P_TX_LS_DATA),
			ID(P_TX_BEACON_EN),
			ID(P_TX_SWING),
			ID(P_TX_RXDET_REQ),
			ID(P_TX_RATE),
			ID(P_TX_BUSWIDTH),
			ID(P_TX_FREERUN_BUSWIDTH),
			ID(P_TX_MARGIN),
			ID(P_TX_PMA_RST),
			ID(P_TX_LANE_POWERDOWN),
			ID(P_TX_PIC_EN),
			ID(P_RX_RATE),
			ID(P_RX_BUSWIDTH),
			ID(P_RX_HIGHZ),
			ID(P_CIM_CLK_ALIGNER_RX),
			ID(P_CIM_CLK_ALIGNER_TX),
			ID(P_ALIGN_MODE_VALID_RX),
			ID(P_ALIGN_MODE_RX),
			ID(P_ALIGN_MODE_VALID_TX),
			ID(P_ALIGN_MODE_TX),
			ID(PMA_HPLL_CK0),
			ID(PMA_HPLL_CK90),
			ID(PMA_HPLL_CK180),
			ID(PMA_HPLL_CK270),
			ID(PMA_HPLL_READY_IN),
			ID(PMA_HPLL_REFCLK_IN),
			ID(PMA_TX_SYNC_HPLL_IN),
			ID(P_LPLL_REFCLK_IN),
			ID(P_TX_RATE_CHANGE_ON_0),
			ID(P_TX_RATE_CHANGE_ON_1),
			ID(P_TX_SYNC),
			ID(P_RX_SDN),
			ID(P_RX_SDP),
			ID(P_CDR_PICTRL_OW),
			ID(P_CDR_PICTRL_OW_VAL)},
		       {ID(P_CFG_READY),
			ID(P_CFG_RDATA),
			ID(P_CFG_INT),
			ID(LANE_COUT_BUS_FORWARD),
			ID(LANE_COUT_BUS_BACKWARD),
			ID(P_RX_PRBS_ERROR),
			ID(P_PCS_RX_MCB_STATUS),
			ID(P_PCS_LSM_SYNCED),
			ID(P_RDATA),
			ID(P_RXDVLD),
			ID(P_RXDVLD_H),
			ID(P_RXSTATUS),
			ID(P_EM_ERROR_CNT),
			ID(P_LPLL_READY),
			ID(P_RX_SIGDET_STATUS),
			ID(P_RX_SATA_COMINIT),
			ID(P_RX_SATA_COMWAKE),
			ID(P_RX_LS_DATA),
			ID(P_RX_READY),
			ID(P_TEST_STATUS),
			ID(P_TX_RXDET_STATUS),
			ID(P_RCLK2FABRIC),
			ID(P_TCLK2FABRIC),
			ID(P_CA_ALIGN_RX),
			ID(P_CA_ALIGN_TX),
			ID(P_TX_SDN),
			ID(P_TX_SDP)},
		       false);
	ct->setup_type(ID(GTP_HSSTHP_LANE_t),
		       {ID(P_RX_CLK_FR_CORE),
			ID(P_RCLK2_FR_CORE),
			ID(P_TX_CLK_FR_CORE),
			ID(P_TCLK2_FR_CORE),
			ID(P_PCS_RX_RST),
			ID(P_PCS_TX_RST),
			ID(P_EXT_BRIDGE_PCS_RST),
			ID(P_CFG_RST),
			ID(P_CFG_CLK),
			ID(P_CFG_PSEL),
			ID(P_CFG_ENABLE),
			ID(P_CFG_WRITE),
			ID(P_CFG_ADDR),
			ID(P_CFG_WDATA),
			ID(LANE_CIN_BUS_FORWARD),
			ID(LANE_CIN_BUS_BACKWARD),
			ID(P_TDATA),
			ID(P_PCIE_EI_H),
			ID(P_PCIE_EI_L),
			ID(P_TX_DEEMP),
			ID(P_TX_DEEMP_POST_SEL),
			ID(P_BLK_ALIGN_CTRL),
			ID(P_TX_ENC_TYPE),
			ID(P_RX_DEC_TYPE),
			ID(P_PCS_BIT_SLIP),
			ID(P_PCS_WORD_ALIGN_EN),
			ID(P_RX_POLARITY_INVERT),
			ID(P_PCS_MCB_EXT_EN),
			ID(P_PCS_NEAREND_LOOP),
			ID(P_PCS_FAREND_LOOP),
			ID(P_PMA_NEAREND_PLOOP),
			ID(P_PMA_NEAREND_SLOOP),
			ID(P_PMA_FAREND_PLOOP),
			ID(P_PCS_PRBS_EN),
			ID(P_LANE_POWERDOWN),
			ID(P_LANE_RST),
			ID(P_RX_LANE_POWERDOWN),
			ID(P_RX_PMA_RST),
			ID(P_RX_CDR_RST),
			ID(P_RX_CLKPATH_RST),
			ID(P_RX_DFE_RST),
			ID(P_RX_LEQ_RST),
			ID(P_RX_SLIDING_RST),
			ID(P_RX_DFE_EN),
			ID(P_RX_T1_EN),
			ID(P_RX_CDRX_EN),
			ID(P_RX_T1_DFE_EN),
			ID(P_RX_T2_DFE_EN),
			ID(P_RX_T3_DFE_EN),
			ID(P_RX_T4_DFE_EN),
			ID(P_RX_T5_DFE_EN),
			ID(P_RX_T6_DFE_EN),
			ID(P_RX_SLIDING_EN),
			ID(P_RX_EYE_RST),
			ID(P_RX_EYE_EN),
			ID(P_RX_EYE_TAP),
			ID(P_RX_PIC_EYE),
			ID(P_RX_PIC_FASTLOCK),
			ID(P_RX_PIC_FASTLOCK_STROBE),
			ID(P_EM_RD_TRIGGER),
			ID(P_EM_MODE_CTRL),
			ID(P_RX_CTLE_DCCAL_RST),
			ID(P_RX_SLICER_DCCAL_RST),
			ID(P_RX_SLICER_DCCAL_EN),
			ID(P_RX_CTLE_DCCAL_EN),
			ID(P_RX_SLIP_RST),
			ID(P_RX_SLIP_EN),
			ID(P_LPLL_POWERDOWN),
			ID(P_LPLL_RST),
			ID(P_LPLL_LOCKDET_RST),
			ID(P_TX_LS_DATA),
			ID(P_TX_BEACON_EN),
			ID(P_TX_SWING),
			ID(P_TX_RXDET_REQ),
			ID(P_TX_RATE),
			ID(P_TX_BUSWIDTH),
			ID(P_TX_FREERUN_BUSWIDTH),
			ID(P_TX_MARGIN),
			ID(P_TX_PMA_RST),
			ID(P_TX_LANE_POWERDOWN),
			ID(P_TX_PIC_EN),
			ID(P_RX_RATE),
			ID(P_RX_BUSWIDTH),
			ID(P_RX_HIGHZ),
			ID(P_CIM_CLK_ALIGNER_RX),
			ID(P_CIM_CLK_ALIGNER_TX),
			ID(P_ALIGN_MODE_VALID_RX),
			ID(P_ALIGN_MODE_RX),
			ID(P_ALIGN_MODE_VALID_TX),
			ID(P_ALIGN_MODE_TX),
			ID(PMA_HPLL_CK0),
			ID(PMA_HPLL_CK90),
			ID(PMA_HPLL_CK180),
			ID(PMA_HPLL_CK270),
			ID(PMA_HPLL_READY_IN),
			ID(PMA_HPLL_REFCLK_IN),
			ID(PMA_IPN50U_IN),
			ID(PMA_LPLL_REFCLK),
			ID(PMA_RES_CAL_I),
			ID(PMA_TX_SYNC_HPLL),
			ID(PMA_TX_RATE_CHANGE_ON_0),
			ID(PMA_TX_RATE_CHANGE_ON_1),
			ID(PMA_TX_SYNC),
			ID(P_RX_SDN),
			ID(P_RX_SDP)},
		       {ID(P_CFG_READY),
			ID(P_CFG_RDATA),
			ID(P_CFG_INT),
			ID(LANE_COUT_BUS_FORWARD),
			ID(LANE_COUT_BUS_BACKWARD),
			ID(P_RX_PRBS_ERROR),
			ID(P_PCS_RX_MCB_STATUS),
			ID(P_PCS_LSM_SYNCED),
			ID(P_RDATA),
			ID(P_RXDVLD),
			ID(P_RXDVLD_H),
			ID(P_RXSTATUS),
			ID(P_EM_ERROR_CNT),
			ID(P_LPLL_READY),
			ID(P_RX_SIGDET_STATUS),
			ID(P_RX_SATA_COMINIT),
			ID(P_RX_SATA_COMWAKE),
			ID(P_RX_LS_DATA),
			ID(P_RX_READY),
			ID(P_TEST_STATUS),
			ID(P_TX_RXDET_STATUS),
			ID(P_RCLK2FABRIC),
			ID(P_TCLK2FABRIC),
			ID(P_CA_ALIGN_RX),
			ID(P_CA_ALIGN_TX),
			ID(P_TX_SDN),
			ID(P_TX_SDP)},
		       false);
	ct->setup_type(ID(GTP_IDDR_E1), {ID(D), ID(CLK), ID(CE), ID(RS)}, {ID(Q0), ID(Q1)}, false);
	ct->setup_type(ID(GTP_INBUF), {ID(I)}, {ID(O)}, false);
	ct->setup_type(ID(GTP_INBUFDS), {ID(I), ID(IB)}, {ID(O)}, false);
	ct->setup_type(ID(GTP_INBUFDS_E1), {ID(I), ID(IB)}, {ID(O), ID(OB)}, false);
	ct->setup_type(ID(GTP_INBUFE), {ID(EN), ID(I)}, {ID(O)}, false);
	ct->setup_type(ID(GTP_INBUFEDS), {ID(EN), ID(I), ID(IB)}, {ID(O)}, false);
	ct->setup_type(ID(GTP_INBUFEDS_E1), {ID(EN), ID(I), ID(IB)}, {ID(O), ID(OB)}, false);
	ct->setup_type(ID(GTP_INBUFG), {ID(I)}, {ID(O)}, false);
	ct->setup_type(ID(GTP_INBUFGDS), {ID(I), ID(IB)}, {ID(O)}, false);
	ct->setup_type(ID(GTP_INV), {ID(I)}, {ID(Z)}, false);
	ct->setup_type(ID(GTP_IOBUF), {ID(I), ID(T)}, {ID(O)}, false);
	ct->setup_type(ID(GTP_IOBUF_RX_MIPI), {ID(I_LP), ID(IB_LP), ID(T), ID(TB), ID(M)}, {ID(O_LP), ID(OB_LP), ID(O_HS)}, false);
	ct->setup_type(ID(GTP_IOBUF_TX_MIPI), {ID(I_LP), ID(IB_LP), ID(I_HS), ID(T), ID(TB), ID(M)}, {ID(O_LP), ID(OB_LP)}, false);
	ct->setup_type(ID(GTP_IOBUFCO), {ID(I), ID(T)}, {ID(O)}, false);
	ct->setup_type(ID(GTP_IOBUFCO_E1), {ID(I), ID(IB), ID(T), ID(TB)}, {ID(O)}, false);
	ct->setup_type(ID(GTP_IOBUFDS), {ID(I), ID(T)}, {ID(O)}, false);
	ct->setup_type(ID(GTP_IOBUFE), {ID(I), ID(EN), ID(T)}, {ID(O)}, false);
	ct->setup_type(ID(GTP_IOBUFECO), {ID(I), ID(EN), ID(T)}, {ID(O)}, false);
	ct->setup_type(ID(GTP_IOBUFEDS), {ID(I), ID(EN), ID(T)}, {ID(O)}, false);
	ct->setup_type(ID(GTP_IOCLKBUF), {ID(CLKIN), ID(DI)}, {ID(CLKOUT)}, false);
	ct->setup_type(ID(GTP_IOCLKDIV_E2), {ID(CLKIN), ID(RST_N), ID(CE)}, {ID(CLKDIVOUT)}, false);
	ct->setup_type(ID(GTP_IOCLKDIV_E3), {ID(RST), ID(CLKIN)}, {ID(CLKDIVOUT)}, false);
	ct->setup_type(ID(GTP_IODELAY_E2), {ID(DI), ID(DELAY_SEL), ID(DELAY_STEP), ID(EN_N)}, {ID(DO)}, false);
	ct->setup_type(ID(GTP_IPAL_E2), {ID(RST_N), ID(CLK), ID(CS_N), ID(RW_SEL), ID(DI)},
		       {ID(DO), ID(RBCRC_ERR), ID(RBCRC_VALID), ID(ECC_VALID), ID(ECC_INDEX), ID(SERROR), ID(DERROR), ID(SEU_FRAME_ADDR),
			ID(SEU_COLUMN_ADDR), ID(SEU_REGION_ADDR), ID(SEU_FRAME_NADDR), ID(SEU_COLUMN_NADDR), ID(SEU_REGION_NADDR), ID(PRCFG_OVER),
			ID(PRCFG_ERR), ID(DRCFG_OVER), ID(DRCFG_ERR)},
		       false);
	ct->setup_type(ID(GTP_ISERDES_E2),
		       {ID(RST), ID(ICE0), ID(ICE1), ID(DESCLK), ID(ICLK), ID(ICLKB), ID(OCLK), ID(ICLKDIV), ID(DI), ID(BITSLIP), ID(ISHIFTIN0),
			ID(ISHIFTIN1), ID(IFIFO_WADDR), ID(IFIFO_RADDR)},
		       {ID(DO), ID(ISHIFTOUT0), ID(ISHIFTOUT1)}, false);
	ct->setup_type(ID(GTP_ISERDES_FIFO), {ID(DIN), ID(VALID_I), ID(RST), ID(EN), ID(WCLK), ID(RCLK)},
		       {ID(DOUT), ID(VALID_O), ID(EMPTY), ID(FULL)}, false);
	ct->setup_type(ID(GTP_JTAGIF), {ID(TCK), ID(TMS), ID(TDI)}, {ID(TDO)}, false);
	ct->setup_type(ID(GTP_KEYRAM), {ID(ERASE_KEY_N)}, {}, false);
	ct->setup_type(ID(GTP_LUT1), {ID(I0)}, {ID(Z)}, false);
	ct->setup_type(ID(GTP_LUT2), {ID(I0), ID(I1)}, {ID(Z)}, false);
	ct->setup_type(ID(GTP_LUT3), {ID(I0), ID(I1), ID(I2)}, {ID(Z)}, false);
	ct->setup_type(ID(GTP_LUT4), {ID(I0), ID(I1), ID(I2), ID(I3)}, {ID(Z)}, false);
	ct->setup_type(ID(GTP_LUT5), {ID(I0), ID(I1), ID(I2), ID(I3), ID(I4)}, {ID(Z)}, false);
	ct->setup_type(ID(GTP_LUT6), {ID(I0), ID(I1), ID(I2), ID(I3), ID(I4), ID(I5)}, {ID(Z)}, false);
	ct->setup_type(ID(GTP_LUT6CARRY), {ID(CIN), ID(I0), ID(I1), ID(I2), ID(I3), ID(I4), ID(I5)}, {ID(COUT), ID(Z)}, false);
	ct->setup_type(ID(GTP_LUT6D), {ID(I0), ID(I1), ID(I2), ID(I3), ID(I4), ID(I5)}, {ID(Z), ID(Z5)}, false);
	ct->setup_type(ID(GTP_LUT7), {ID(I0), ID(I1), ID(I2), ID(I3), ID(I4), ID(I5), ID(I6)}, {ID(Z)}, false);
	ct->setup_type(ID(GTP_LUT8), {ID(I0), ID(I1), ID(I2), ID(I3), ID(I4), ID(I5), ID(I6), ID(I7)}, {ID(Z)}, false);
	ct->setup_type(ID(GTP_MONITOR_E1), {ID(RST_N), ID(CLK), ID(EN), ID(SAMPLE), ID(SEL)}, {ID(DATA), ID(DATA_VALID), ID(READY)}, false);
	ct->setup_type(ID(GTP_MONITOR_E1_DFT),
		       {ID(RST_N), ID(CLK), ID(EN), ID(SAMPLE), ID(SEL), ID(TEST_BIST_MODE), ID(TEST_BIST_START), ID(TEST_TDI), ID(TEST_TCK),
			ID(TEST_FLG_JTAG), ID(TEST_SHIFTDR), ID(TEST_CLOCKDR), ID(TEST_CAPTUREDR), ID(TEST_UPDATEDR), ID(TEST_BIST_REF_MAX),
			ID(TEST_BIST_REF_MIN)},
		       {ID(DATA), ID(DATA_VALID), ID(READY), ID(TEST_TDO), ID(TEST_BIST_VALID), ID(TEST_BIST_ERROR)}, false);
	ct->setup_type(ID(GTP_MUX2LUT7), {ID(I0), ID(I1), ID(S)}, {ID(Z)}, false);
	ct->setup_type(ID(GTP_MUX2LUT8), {ID(I0), ID(I1), ID(S)}, {ID(Z)}, false);
	ct->setup_type(ID(GTP_ODDR_E1), {ID(D0), ID(D1), ID(CLK), ID(CE), ID(RS)}, {ID(Q)}, false);
	ct->setup_type(ID(GTP_ONE), {}, {ID(Z)}, false);
	ct->setup_type(ID(GTP_OSC_E4), {ID(EN_N)}, {ID(CLKOUT)}, false);
	ct->setup_type(ID(GTP_OSERDES_E2),
		       {ID(RST), ID(OCE), ID(TCE), ID(OCLKDIV), ID(SERCLK), ID(OCLK), ID(MIPI_CTRL), ID(UPD0_SHIFT), ID(UPD1_SHIFT), ID(OSHIFTIN0),
			ID(OSHIFTIN1), ID(DI), ID(TI), ID(TBYTE_IN)},
		       {ID(OSHIFTOUT0), ID(OSHIFTOUT1), ID(TQ), ID(DO), ID(TFB), ID(TERM_FB)}, false);
	ct->setup_type(ID(GTP_OSERDES_FIFO), {ID(DIN), ID(TIN), ID(RST), ID(EN), ID(WCLK), ID(RCLK)}, {ID(DOUT), ID(TOUT), ID(EMPTY), ID(FULL)},
		       false);
	ct->setup_type(ID(GTP_OUTBUF), {ID(I)}, {ID(O)}, false);
	ct->setup_type(ID(GTP_OUTBUFCO), {ID(I)}, {ID(O), ID(OB)}, false);
	ct->setup_type(ID(GTP_OUTBUFCO_E1), {ID(I), ID(IB)}, {ID(O), ID(OB)}, false);
	ct->setup_type(ID(GTP_OUTBUFDS), {ID(I)}, {ID(O), ID(OB)}, false);
	ct->setup_type(ID(GTP_OUTBUFT), {ID(I), ID(T)}, {ID(O)}, false);
	ct->setup_type(ID(GTP_OUTBUFTCO), {ID(I), ID(T)}, {ID(O), ID(OB)}, false);
	ct->setup_type(ID(GTP_OUTBUFTCO_E1), {ID(I), ID(IB), ID(T), ID(TB)}, {ID(O), ID(OB)}, false);
	ct->setup_type(ID(GTP_OUTBUFTDS), {ID(I), ID(T)}, {ID(O), ID(OB)}, false);
	ct->setup_type(ID(GTP_PCIEGEN2),
		       {ID(MEM_CLK),
			ID(PCLK),
			ID(PCLK_DIV2),
			ID(BUTTON_RST),
			ID(POWER_UP_RST),
			ID(PERST),
			ID(APP_INIT_RST),
			ID(DEVICE_TYPE),
			ID(RX_LANE_FLIP_EN),
			ID(TX_LANE_FLIP_EN),
			ID(APP_LTSSM_EN),
			ID(APP_REQ_RETRY_EN),
			ID(AXIS_MASTER_TREADY),
			ID(TRGT1_RADM_PKT_HALT),
			ID(AXIS_SLAVE0_TVALID),
			ID(AXIS_SLAVE0_TDATA),
			ID(AXIS_SLAVE0_TLAST),
			ID(AXIS_SLAVE0_TUSER),
			ID(AXIS_SLAVE1_TVALID),
			ID(AXIS_SLAVE1_TDATA),
			ID(AXIS_SLAVE1_TLAST),
			ID(AXIS_SLAVE1_TUSER),
			ID(AXIS_SLAVE2_TVALID),
			ID(AXIS_SLAVE2_TDATA),
			ID(AXIS_SLAVE2_TLAST),
			ID(AXIS_SLAVE2_TUSER),
			ID(DBI_ADDR),
			ID(DBI_DIN),
			ID(DBI_CS),
			ID(DBI_CS2),
			ID(DBI_WR),
			ID(APP_DBI_RO_WR_DISABLE),
			ID(SEDI),
			ID(SEDI_ACK),
			ID(SYS_INT),
			ID(VEN_MSI_REQ),
			ID(VEN_MSI_TC),
			ID(VEN_MSI_VECTOR),
			ID(CFG_MSI_PENDING),
			ID(MSIX_ADDR),
			ID(MSIX_DATA),
			ID(OUTBAND_PWRUP_CMD),
			ID(APP_REQ_ENTR_L1),
			ID(APP_READY_ENTR_L23),
			ID(APP_REQ_EXIT_L1),
			ID(APP_XFER_PENDING),
			ID(APPS_PM_XMT_TURNOFF),
			ID(APP_UNLOCK_MSG),
			ID(APPS_PM_XMT_PME),
			ID(APP_CLK_PM_EN),
			ID(SYS_AUX_PWR_DET),
			ID(APP_HDR_VALID),
			ID(APP_HDR_LOG),
			ID(APP_ERR_BUS),
			ID(APP_ERR_ADVISORY),
			ID(DIAG_CTRL_BUS),
			ID(DYN_DEBUG_INFO_SEL),
			ID(APP_RAS_DES_SD_HOLD_LTSSM),
			ID(APP_RAS_DES_TBA_CTRL),
			ID(PHY_MAC_RXELECIDLE),
			ID(PHY_MAC_PHYSTATUS),
			ID(PHY_MAC_RXDATA),
			ID(PHY_MAC_RXDATAK),
			ID(PHY_MAC_RXVALID),
			ID(PHY_MAC_RXSTATUS),
			ID(P_DATAQ_DATAOUT),
			ID(RETRYRAM_XDLH_DATA),
			ID(P_HDRQ_DATAOUT),
			ID(RAM_TEST_EN),
			ID(RAM_TEST_ADDRH),
			ID(RETRY_TEST_DATA_EN),
			ID(RAM_TEST_MODE_N)},
		       {ID(CORE_RST_N),
			ID(TRAINING_RST_N),
			ID(PHY_RST_N),
			ID(SMLH_LINK_UP),
			ID(RDLH_LINK_UP),
			ID(SMLH_LTSSM_STATE),
			ID(AXIS_MASTER_TVALID),
			ID(AXIS_MASTER_TDATA),
			ID(AXIS_MASTER_TKEEP),
			ID(AXIS_MASTER_TLAST),
			ID(AXIS_MASTER_TUSER),
			ID(RADM_GRANT_TLP_TYPE),
			ID(AXIS_SLAVE0_TREADY),
			ID(AXIS_SLAVE1_TREADY),
			ID(AXIS_SLAVE2_TREADY),
			ID(PM_XTLH_BLOCK_TLP),
			ID(LBC_DBI_ACK),
			ID(LBC_DBI_DOUT),
			ID(SEDO),
			ID(SEDO_EN),
			ID(CFG_INT_DISABLE),
			ID(INTA_GRT_MUX),
			ID(INTB_GRT_MUX),
			ID(INTC_GRT_MUX),
			ID(INTD_GRT_MUX),
			ID(VEN_MSI_GRANT),
			ID(CFG_MSI_EN),
			ID(CFG_MSIX_EN),
			ID(CFG_MSIX_FUNC_MASK),
			ID(RADM_PM_TURNOFF),
			ID(RADM_MSG_UNLOCK),
			ID(PM_STATUS),
			ID(PM_DSTATE),
			ID(AUX_PM_EN),
			ID(PM_PME_EN),
			ID(PM_LINKST_IN_L0S),
			ID(PM_LINKST_IN_L1),
			ID(PM_LINKST_IN_L2),
			ID(PM_LINKST_L2_EXIT),
			ID(WAKE),
			ID(RADM_PM_PME),
			ID(RADM_PM_TO_ACK),
			ID(PM_MASTER_STATE),
			ID(PM_SLAVE_STATE),
			ID(CFG_SEND_COR_ERR_MUX),
			ID(CFG_SEND_NF_ERR_MUX),
			ID(CFG_SEND_F_ERR_MUX),
			ID(CFG_SYS_ERR_RC),
			ID(CFG_AER_RC_ERR_MUX),
			ID(RADM_CPL_TIMEOUT),
			ID(RADM_TIMEOUT_CPL_TC),
			ID(RADM_TIMEOUT_CPL_TAG),
			ID(RADM_TIMEOUT_CPL_ATTR),
			ID(RADM_TIMEOUT_CPL_LEN),
			ID(CFG_MAX_RD_REQ_SIZE),
			ID(CFG_BUS_MASTER_EN),
			ID(CFG_MAX_PAYLOAD_SIZE),
			ID(CFG_RCB),
			ID(CFG_MEM_SPACE_EN),
			ID(CFG_PM_NO_SOFT_RST),
			ID(CFG_CRS_SW_VIS_EN),
			ID(CFG_NO_SNOOP_EN),
			ID(CFG_RELAX_ORDER_EN),
			ID(CFG_TPH_REQ_EN),
			ID(CFG_PF_TPH_ST_MODE),
			ID(CFG_PBUS_NUM),
			ID(CFG_PBUS_DEV_NUM),
			ID(RBAR_CTRL_UPDATE),
			ID(CFG_ATOMIC_REQ_EN),
			ID(CFG_ATOMIC_EGRESS_BLOCK),
			ID(CFG_EXT_TAG_EN),
			ID(RADM_IDLE),
			ID(RADM_Q_NOT_EMPTY),
			ID(RADM_QOVERFLOW),
			ID(CFG_LINK_AUTO_BW_MUX),
			ID(CFG_BW_MGT_MUX),
			ID(CFG_PME_MUX),
			ID(DEBUG_INFO_MUX),
			ID(CFG_IDO_REQ_EN),
			ID(CFG_IDO_CPL_EN),
			ID(XADM_PH_CDTS),
			ID(XADM_PD_CDTS),
			ID(XADM_NPH_CDTS),
			ID(XADM_NPD_CDTS),
			ID(XADM_CPLH_CDTS),
			ID(XADM_CPLD_CDTS),
			ID(MAC_PHY_POWERDOWN),
			ID(MAC_PHY_TXDATA),
			ID(MAC_PHY_TXDATAK),
			ID(MAC_PHY_TXDETECTRX_LOOPBACK),
			ID(MAC_PHY_TXELECIDLE_L),
			ID(MAC_PHY_TXELECIDLE_H),
			ID(MAC_PHY_TXCOMPLIANCE),
			ID(MAC_PHY_RXPOLARITY),
			ID(MAC_PHY_RATE),
			ID(MAC_PHY_TXDEEMPH),
			ID(MAC_PHY_TXMARGIN),
			ID(MAC_PHY_TXSWING),
			ID(CFG_HW_AUTO_SP_DIS),
			ID(P_DATAQ_ADDRA),
			ID(P_DATAQ_ADDRB),
			ID(P_DATAQ_DATAIN),
			ID(P_DATAQ_ENA),
			ID(P_DATAQ_ENB),
			ID(P_DATAQ_WEA),
			ID(XDLH_RETRYRAM_ADDR),
			ID(XDLH_RETRYRAM_DATA),
			ID(XDLH_RETRYRAM_WE),
			ID(XDLH_RETRYRAM_EN),
			ID(P_HDRQ_ADDRA),
			ID(P_HDRQ_ADDRB),
			ID(P_HDRQ_DATAIN),
			ID(P_HDRQ_ENA),
			ID(P_HDRQ_ENB),
			ID(P_HDRQ_WEA)},
		       false);
	ct->setup_type(ID(GTP_PCIEGEN2_DFT),
		       {ID(MEM_CLK),
			ID(PCLK),
			ID(PCLK_DIV2),
			ID(BUTTON_RST),
			ID(POWER_UP_RST),
			ID(PERST),
			ID(APP_INIT_RST),
			ID(DEVICE_TYPE),
			ID(RX_LANE_FLIP_EN),
			ID(TX_LANE_FLIP_EN),
			ID(APP_LTSSM_EN),
			ID(APP_REQ_RETRY_EN),
			ID(AXIS_MASTER_TREADY),
			ID(TRGT1_RADM_PKT_HALT),
			ID(AXIS_SLAVE0_TVALID),
			ID(AXIS_SLAVE0_TDATA),
			ID(AXIS_SLAVE0_TLAST),
			ID(AXIS_SLAVE0_TUSER),
			ID(AXIS_SLAVE1_TVALID),
			ID(AXIS_SLAVE1_TDATA),
			ID(AXIS_SLAVE1_TLAST),
			ID(AXIS_SLAVE1_TUSER),
			ID(AXIS_SLAVE2_TVALID),
			ID(AXIS_SLAVE2_TDATA),
			ID(AXIS_SLAVE2_TLAST),
			ID(AXIS_SLAVE2_TUSER),
			ID(DBI_ADDR),
			ID(DBI_DIN),
			ID(DBI_CS),
			ID(DBI_CS2),
			ID(DBI_WR),
			ID(APP_DBI_RO_WR_DISABLE),
			ID(SEDI),
			ID(SEDI_ACK),
			ID(SYS_INT),
			ID(VEN_MSI_REQ),
			ID(VEN_MSI_TC),
			ID(VEN_MSI_VECTOR),
			ID(CFG_MSI_PENDING),
			ID(MSIX_ADDR),
			ID(MSIX_DATA),
			ID(OUTBAND_PWRUP_CMD),
			ID(APP_REQ_ENTR_L1),
			ID(APP_READY_ENTR_L23),
			ID(APP_REQ_EXIT_L1),
			ID(APP_XFER_PENDING),
			ID(APPS_PM_XMT_TURNOFF),
			ID(APP_UNLOCK_MSG),
			ID(APPS_PM_XMT_PME),
			ID(APP_CLK_PM_EN),
			ID(SYS_AUX_PWR_DET),
			ID(APP_HDR_VALID),
			ID(APP_HDR_LOG),
			ID(APP_ERR_BUS),
			ID(APP_ERR_ADVISORY),
			ID(DIAG_CTRL_BUS),
			ID(DYN_DEBUG_INFO_SEL),
			ID(APP_RAS_DES_SD_HOLD_LTSSM),
			ID(APP_RAS_DES_TBA_CTRL),
			ID(PHY_MAC_RXELECIDLE),
			ID(PHY_MAC_PHYSTATUS),
			ID(PHY_MAC_RXDATA),
			ID(PHY_MAC_RXDATAK),
			ID(PHY_MAC_RXVALID),
			ID(PHY_MAC_RXSTATUS),
			ID(P_DATAQ_DATAOUT),
			ID(RETRYRAM_XDLH_DATA),
			ID(P_HDRQ_DATAOUT),
			ID(RAM_TEST_EN),
			ID(RAM_TEST_ADDRH),
			ID(RETRY_TEST_DATA_EN),
			ID(RAM_TEST_MODE_N),
			ID(TEST_SE_N),
			ID(TEST_RST_N),
			ID(TEST_MODE_N)},
		       {ID(CORE_RST_N),
			ID(TRAINING_RST_N),
			ID(PHY_RST_N),
			ID(SMLH_LINK_UP),
			ID(RDLH_LINK_UP),
			ID(SMLH_LTSSM_STATE),
			ID(AXIS_MASTER_TVALID),
			ID(AXIS_MASTER_TDATA),
			ID(AXIS_MASTER_TKEEP),
			ID(AXIS_MASTER_TLAST),
			ID(AXIS_MASTER_TUSER),
			ID(RADM_GRANT_TLP_TYPE),
			ID(AXIS_SLAVE0_TREADY),
			ID(AXIS_SLAVE1_TREADY),
			ID(AXIS_SLAVE2_TREADY),
			ID(PM_XTLH_BLOCK_TLP),
			ID(LBC_DBI_ACK),
			ID(LBC_DBI_DOUT),
			ID(SEDO),
			ID(SEDO_EN),
			ID(CFG_INT_DISABLE),
			ID(INTA_GRT_MUX),
			ID(INTB_GRT_MUX),
			ID(INTC_GRT_MUX),
			ID(INTD_GRT_MUX),
			ID(VEN_MSI_GRANT),
			ID(CFG_MSI_EN),
			ID(CFG_MSIX_EN),
			ID(CFG_MSIX_FUNC_MASK),
			ID(RADM_PM_TURNOFF),
			ID(RADM_MSG_UNLOCK),
			ID(PM_STATUS),
			ID(PM_DSTATE),
			ID(AUX_PM_EN),
			ID(PM_PME_EN),
			ID(PM_LINKST_IN_L0S),
			ID(PM_LINKST_IN_L1),
			ID(PM_LINKST_IN_L2),
			ID(PM_LINKST_L2_EXIT),
			ID(WAKE),
			ID(RADM_PM_PME),
			ID(RADM_PM_TO_ACK),
			ID(PM_MASTER_STATE),
			ID(PM_SLAVE_STATE),
			ID(CFG_SEND_COR_ERR_MUX),
			ID(CFG_SEND_NF_ERR_MUX),
			ID(CFG_SEND_F_ERR_MUX),
			ID(CFG_SYS_ERR_RC),
			ID(CFG_AER_RC_ERR_MUX),
			ID(RADM_CPL_TIMEOUT),
			ID(RADM_TIMEOUT_CPL_TC),
			ID(RADM_TIMEOUT_CPL_TAG),
			ID(RADM_TIMEOUT_CPL_ATTR),
			ID(RADM_TIMEOUT_CPL_LEN),
			ID(CFG_MAX_RD_REQ_SIZE),
			ID(CFG_BUS_MASTER_EN),
			ID(CFG_MAX_PAYLOAD_SIZE),
			ID(CFG_RCB),
			ID(CFG_MEM_SPACE_EN),
			ID(CFG_PM_NO_SOFT_RST),
			ID(CFG_CRS_SW_VIS_EN),
			ID(CFG_NO_SNOOP_EN),
			ID(CFG_RELAX_ORDER_EN),
			ID(CFG_TPH_REQ_EN),
			ID(CFG_PF_TPH_ST_MODE),
			ID(CFG_PBUS_NUM),
			ID(CFG_PBUS_DEV_NUM),
			ID(RBAR_CTRL_UPDATE),
			ID(CFG_ATOMIC_REQ_EN),
			ID(CFG_ATOMIC_EGRESS_BLOCK),
			ID(CFG_EXT_TAG_EN),
			ID(RADM_IDLE),
			ID(RADM_Q_NOT_EMPTY),
			ID(RADM_QOVERFLOW),
			ID(CFG_LINK_AUTO_BW_MUX),
			ID(CFG_BW_MGT_MUX),
			ID(CFG_PME_MUX),
			ID(DEBUG_INFO_MUX),
			ID(CFG_IDO_REQ_EN),
			ID(CFG_IDO_CPL_EN),
			ID(XADM_PH_CDTS),
			ID(XADM_PD_CDTS),
			ID(XADM_NPH_CDTS),
			ID(XADM_NPD_CDTS),
			ID(XADM_CPLH_CDTS),
			ID(XADM_CPLD_CDTS),
			ID(MAC_PHY_POWERDOWN),
			ID(MAC_PHY_TXDATA),
			ID(MAC_PHY_TXDATAK),
			ID(MAC_PHY_TXDETECTRX_LOOPBACK),
			ID(MAC_PHY_TXELECIDLE_L),
			ID(MAC_PHY_TXELECIDLE_H),
			ID(MAC_PHY_TXCOMPLIANCE),
			ID(MAC_PHY_RXPOLARITY),
			ID(MAC_PHY_RATE),
			ID(MAC_PHY_TXDEEMPH),
			ID(MAC_PHY_TXMARGIN),
			ID(MAC_PHY_TXSWING),
			ID(CFG_HW_AUTO_SP_DIS),
			ID(P_DATAQ_ADDRA),
			ID(P_DATAQ_ADDRB),
			ID(P_DATAQ_DATAIN),
			ID(P_DATAQ_ENA),
			ID(P_DATAQ_ENB),
			ID(P_DATAQ_WEA),
			ID(XDLH_RETRYRAM_ADDR),
			ID(XDLH_RETRYRAM_DATA),
			ID(XDLH_RETRYRAM_WE),
			ID(XDLH_RETRYRAM_EN),
			ID(P_HDRQ_ADDRA),
			ID(P_HDRQ_ADDRB),
			ID(P_HDRQ_DATAIN),
			ID(P_HDRQ_ENA),
			ID(P_HDRQ_ENB),
			ID(P_HDRQ_WEA)},
		       false);
	ct->setup_type(ID(GTP_PCIEGEN3),
		       {ID(PCLK),
			ID(PCLK_DIV2),
			ID(MEM_CLK),
			ID(USER_CLK),
			ID(BUTTON_RST),
			ID(POWER_UP_RST),
			ID(PERST),
			ID(APP_INIT_RST),
			ID(DEVICE_TYPE),
			ID(RX_LANE_FLIP_EN),
			ID(TX_LANE_FLIP_EN),
			ID(APP_LTSSM_ENABLE),
			ID(APP_REQ_RETRY_EN),
			ID(APP_PF_REQ_RETRY_EN),
			ID(APP_VF_REQ_RETRY_EN),
			ID(AXIS_MASTER0_TREADY),
			ID(USER_RCVD_NP_READY),
			ID(USER_RCVD_P_READY),
			ID(AXIS_SLAVE0_TDATA),
			ID(AXIS_SLAVE0_TLAST),
			ID(AXIS_SLAVE0_TUSER),
			ID(AXIS_SLAVE0_TVALID),
			ID(AXIS_SLAVE1_TDATA),
			ID(AXIS_SLAVE1_TLAST),
			ID(AXIS_SLAVE1_TUSER),
			ID(AXIS_SLAVE1_TVALID),
			ID(AXIS_SLAVE2_TDATA),
			ID(AXIS_SLAVE2_TLAST),
			ID(AXIS_SLAVE2_TUSER),
			ID(AXIS_SLAVE2_TVALID),
			ID(APP_DBI_RO_WR_DISABLE),
			ID(DBI_ADDR),
			ID(DBI_CS),
			ID(DBI_CS2),
			ID(DBI_DIN),
			ID(DBI_FUNC_NUM),
			ID(DBI_VFUNC_ACTIVE),
			ID(DBI_VFUNC_NUM),
			ID(DBI_WR),
			ID(SEDI),
			ID(SEDI_ACK),
			ID(SYS_INT),
			ID(CFG_MSI_PENDING),
			ID(CFG_VF_MSI_PENDING),
			ID(VEN_MSI_FUNC_NUM),
			ID(VEN_MSI_REQ),
			ID(VEN_MSI_TC),
			ID(VEN_MSI_VECTOR),
			ID(VEN_MSI_VFUNC_ACTIVE),
			ID(VEN_MSI_VFUNC_NUM),
			ID(MSIX_ADDR),
			ID(MSIX_DATA),
			ID(APP_CLK_PM_EN),
			ID(APPS_PM_VF_XMT_PME),
			ID(APPS_PM_XMT_PME),
			ID(APPS_PM_XMT_TURNOFF),
			ID(APP_UNLOCK_MSG),
			ID(APP_READY_ENTR_L23),
			ID(APP_REQ_ENTR_L1),
			ID(APP_REQ_EXIT_L1),
			ID(CFG_PWR_BUDGET_DATA_REG),
			ID(CFG_PWR_BUDGET_FUNC_NUM),
			ID(CFG_PWR_BUDGET_VALID),
			ID(APP_XFER_PENDING),
			ID(APP_HDR_LOG),
			ID(APP_HDR_VALID),
			ID(APP_ERR_ADVISORY),
			ID(APP_ERR_BUS),
			ID(APP_ERR_FUNC_NUM),
			ID(APP_ERR_VFUNC_ACTIVE),
			ID(APP_ERR_VFUNC_NUM),
			ID(APP_LTR_MSG_FUNC_NUM),
			ID(APP_LTR_MSG_LATENCY),
			ID(APP_LTR_MSG_REQ),
			ID(APP_FLR_PF_DONE),
			ID(APP_FLR_VF_DONE),
			ID(APP_OBFF_CPU_ACTIVE_MSG_REQ),
			ID(APP_OBFF_IDLE_MSG_REQ),
			ID(APP_OBFF_OBFF_MSG_REQ),
			ID(APP_RAS_DES_SD_HOLD_LTSSM),
			ID(DIAG_CTRL_BUS),
			ID(DYN_DEBUG_INFO_SEL),
			ID(PHY_MAC_DIRFEEDBACK),
			ID(PHY_MAC_FOMFEEDBACK),
			ID(PHY_MAC_LOCALFS),
			ID(PHY_MAC_LOCALLF),
			ID(PHY_MAC_LOCAL_TX_COEF_VALID),
			ID(PHY_MAC_LOCAL_TX_PSET_COEF),
			ID(PHY_MAC_PHYSTATUS),
			ID(PHY_MAC_RXDATA),
			ID(PHY_MAC_RXDATAK),
			ID(PHY_MAC_RXDATAVALID),
			ID(PHY_MAC_RXELECIDLE),
			ID(PHY_MAC_RXSTARTBLOCK),
			ID(PHY_MAC_RXSTATUS),
			ID(PHY_MAC_RXSYNCHEADER),
			ID(PHY_MAC_RXVALID),
			ID(PNP_RAM_RD_DATA),
			ID(RETRYRAM_XDLH_DATA),
			ID(TPH_RD_DATA_VALID),
			ID(TPH_RAM_RD_DATA),
			ID(RAM_TEST_EN),
			ID(RAM_TEST_ADDRH),
			ID(RETRY_TEST_DATA_EN),
			ID(RAM_TEST_MODE_N)},
		       {ID(USER_RST_N),
			ID(TRAINING_RST_N),
			ID(PHY_RST_N),
			ID(SMLH_LINK_UP),
			ID(RDLH_LINK_UP),
			ID(SMLH_LTSSM_STATE),
			ID(CFG_2ND_RESET),
			ID(LINK_REQ_RST),
			ID(CFG_VF_BME),
			ID(SMLH_REQ_RST),
			ID(AXIS_MASTER0_TDATA),
			ID(AXIS_MASTER0_TKEEP),
			ID(AXIS_MASTER0_TLAST),
			ID(AXIS_MASTER0_TUSER),
			ID(AXIS_MASTER0_TVALID),
			ID(CORE_AVL_NP_CNT),
			ID(CORE_AVL_P_CNT),
			ID(AXIS_MASTER1_TDATA),
			ID(AXIS_MASTER1_TKEEP),
			ID(AXIS_MASTER1_TUSER),
			ID(AXIS_MASTER1_TVALID),
			ID(AXIS_SLAVE0_TREADY),
			ID(AXIS_SLAVE1_TREADY),
			ID(AXIS_SLAVE2_TREADY),
			ID(RADM_CPL_TIMEOUT),
			ID(RADM_TIMEOUT_CPL_ATTR),
			ID(RADM_TIMEOUT_CPL_LEN),
			ID(RADM_TIMEOUT_CPL_TAG),
			ID(RADM_TIMEOUT_CPL_TC),
			ID(RADM_TIMEOUT_FUNC_NUM),
			ID(RADM_TIMEOUT_VFUNC_ACTIVE),
			ID(RADM_TIMEOUT_VFUNC_NUM),
			ID(LBC_DBI_ACK),
			ID(LBC_DBI_DOUT),
			ID(SEDO),
			ID(SEDO_EN),
			ID(CFG_INT_DISABLE),
			ID(INT_GRT),
			ID(CFG_MSI_EN),
			ID(CFG_MSI_MASK_UPDATE),
			ID(CFG_MULTI_MSI_EN),
			ID(CFG_VF_MSI_EN),
			ID(CFG_VF_MULTI_MSI_EN),
			ID(VEN_MSI_GRANT),
			ID(CFG_MSIX_EN),
			ID(CFG_MSIX_FUNC_MASK),
			ID(CFG_VF_MSIX_EN),
			ID(CFG_VF_MSIX_FUNC_MASK),
			ID(CFG_BW_MGT_MSI),
			ID(CFG_LINK_AUTO_BW_MSI),
			ID(CFG_PME_MSI),
			ID(CFG_BW_MGT_INT),
			ID(CFG_LINK_AUTO_BW_INT),
			ID(CFG_LINK_EQ_REQ_INT),
			ID(CFG_PME_INT),
			ID(CFG_NF_ERR_RPT_EN),
			ID(CFG_NO_SNOOP_EN),
			ID(CFG_OBFF_EN),
			ID(CFG_PBUS_DEV_NUM),
			ID(CFG_PBUS_NUM),
			ID(CFG_MEM_SPACE_EN),
			ID(CFG_EXT_TAG_EN),
			ID(CFG_F_ERR_RPT_EN),
			ID(CFG_ARI_FWD_EN),
			ID(CFG_ATOMIC_EGRESS_BLOCK),
			ID(CFG_ATOMIC_REQ_EN),
			ID(CFG_BUS_MASTER_EN),
			ID(CFG_COR_ERR_RPT_EN),
			ID(CFG_CRS_SW_VIS_EN),
			ID(CFG_MAX_PAYLOAD_SIZE),
			ID(CFG_MAX_RD_REQ_SIZE),
			ID(CFG_VF_EN),
			ID(CFG_TC_ENABLE),
			ID(CFG_RCB),
			ID(CFG_REG_SERREN),
			ID(CFG_RELAX_ORDER_EN),
			ID(RBAR_CTRL_UPDATE),
			ID(AUX_PM_EN),
			ID(PM_DSTATE),
			ID(PM_MASTER_STATE),
			ID(PM_PME_EN),
			ID(PM_SLAVE_STATE),
			ID(PM_STATUS),
			ID(PM_VF_DSTATE),
			ID(PM_VF_PME_EN),
			ID(PM_VF_STATUS),
			ID(PM_XTLH_BLOCK_TLP),
			ID(DPA_SUBSTATE_UPDATE),
			ID(WAKE),
			ID(CFG_PWR_BUDGET_DATA_SEL_REG),
			ID(CFG_PWR_BUDGET_SEL),
			ID(CFG_SEND_COR_ERR),
			ID(CFG_SEND_F_ERR),
			ID(CFG_SEND_NF_ERR),
			ID(CFG_AER_RC_ERR_INT),
			ID(CFG_AER_RC_ERR_MSI),
			ID(CFG_SYS_ERR_RC),
			ID(APP_LTR_MSG_GRANT),
			ID(CFG_LTR_M_EN),
			ID(CFG_DISABLE_LTR_CLR_MSG),
			ID(CFG_FLR_PF_ACTIVE),
			ID(CFG_FLR_VF_ACTIVE),
			ID(CFG_START_VFI),
			ID(CFG_NUM_VF),
			ID(APP_OBFF_MSG_GRANT),
			ID(MSG_RCVD),
			ID(MSG_RCVD_DATA),
			ID(MSG_RCVD_TYPE),
			ID(DEBUG_INFO_MUX),
			ID(CFG_IDO_CPL_EN),
			ID(CFG_IDO_REQ_EN),
			ID(XADM_CPLD_CDTS),
			ID(XADM_CPLH_CDTS),
			ID(XADM_NPD_CDTS),
			ID(XADM_NPH_CDTS),
			ID(XADM_PD_CDTS),
			ID(XADM_PH_CDTS),
			ID(RADM_Q_NOT_EMPTY),
			ID(RADM_QOVERFLOW),
			ID(MAC_PHY_BLOCKALIGNCONTROL),
			ID(MAC_PHY_DIRCHANGE),
			ID(MAC_PHY_FS),
			ID(MAC_PHY_GETLOCAL_PSET_COEF),
			ID(MAC_PHY_INVALID_REQ),
			ID(MAC_PHY_LF),
			ID(MAC_PHY_LOCAL_PSET_INDEX),
			ID(MAC_PHY_POWERDOWN),
			ID(MAC_PHY_RATE),
			ID(MAC_PHY_RXEQEVAL),
			ID(MAC_PHY_RXEQINPROGRESS),
			ID(MAC_PHY_RXPOLARITY),
			ID(MAC_PHY_RXPRESETHINT),
			ID(MAC_PHY_TXCOMPLIANCE),
			ID(MAC_PHY_TXDATA),
			ID(MAC_PHY_TXDATAK),
			ID(MAC_PHY_TXDATAVALID),
			ID(MAC_PHY_TXDEEMPH),
			ID(MAC_PHY_TXDETECTRX_LOOPBACK),
			ID(MAC_PHY_TXELECIDLE_H),
			ID(MAC_PHY_TXELECIDLE_L),
			ID(MAC_PHY_TXMARGIN),
			ID(MAC_PHY_TXSTARTBLOCK),
			ID(MAC_PHY_TXSWING),
			ID(MAC_PHY_TXSYNCHEADER),
			ID(PNP_RAM_RD_ADDR),
			ID(PNP_RAM_RD_EN),
			ID(PNP_RAM_WR_ADDR),
			ID(PNP_RAM_WR_DATA),
			ID(PNP_RAM_WR_EN),
			ID(XDLH_RETRYRAM_ADDR),
			ID(XDLH_RETRYRAM_DATA),
			ID(XDLH_RETRYRAM_EN),
			ID(XDLH_RETRYRAM_WE),
			ID(CFG_PF_TPH_ST_MODE),
			ID(CFG_TPH_REQ_EN),
			ID(CFG_VF_TPH_REQ_EN),
			ID(CFG_VF_TPH_ST_MODE),
			ID(TPH_RAM_ADDR),
			ID(TPH_RAM_FUNC_NUM),
			ID(TPH_RAM_FUNC_ACTIVE),
			ID(TPH_RAM_WR_BYTE_EN),
			ID(TPH_RAM_WR_DATA),
			ID(TPH_RAM_WR_EN)},
		       false);
	ct->setup_type(ID(GTP_PCIEGEN3_DFT),
		       {ID(PCLK),
			ID(PCLK_DIV2),
			ID(MEM_CLK),
			ID(USER_CLK),
			ID(BUTTON_RST),
			ID(POWER_UP_RST),
			ID(PERST),
			ID(APP_INIT_RST),
			ID(DEVICE_TYPE),
			ID(RX_LANE_FLIP_EN),
			ID(TX_LANE_FLIP_EN),
			ID(APP_LTSSM_ENABLE),
			ID(APP_REQ_RETRY_EN),
			ID(APP_PF_REQ_RETRY_EN),
			ID(APP_VF_REQ_RETRY_EN),
			ID(AXIS_MASTER0_TREADY),
			ID(USER_RCVD_NP_READY),
			ID(USER_RCVD_P_READY),
			ID(AXIS_SLAVE0_TDATA),
			ID(AXIS_SLAVE0_TLAST),
			ID(AXIS_SLAVE0_TUSER),
			ID(AXIS_SLAVE0_TVALID),
			ID(AXIS_SLAVE1_TDATA),
			ID(AXIS_SLAVE1_TLAST),
			ID(AXIS_SLAVE1_TUSER),
			ID(AXIS_SLAVE1_TVALID),
			ID(AXIS_SLAVE2_TDATA),
			ID(AXIS_SLAVE2_TLAST),
			ID(AXIS_SLAVE2_TUSER),
			ID(AXIS_SLAVE2_TVALID),
			ID(APP_DBI_RO_WR_DISABLE),
			ID(DBI_ADDR),
			ID(DBI_CS),
			ID(DBI_CS2),
			ID(DBI_DIN),
			ID(DBI_FUNC_NUM),
			ID(DBI_VFUNC_ACTIVE),
			ID(DBI_VFUNC_NUM),
			ID(DBI_WR),
			ID(SEDI),
			ID(SEDI_ACK),
			ID(SYS_INT),
			ID(CFG_MSI_PENDING),
			ID(CFG_VF_MSI_PENDING),
			ID(VEN_MSI_FUNC_NUM),
			ID(VEN_MSI_REQ),
			ID(VEN_MSI_TC),
			ID(VEN_MSI_VECTOR),
			ID(VEN_MSI_VFUNC_ACTIVE),
			ID(VEN_MSI_VFUNC_NUM),
			ID(MSIX_ADDR),
			ID(MSIX_DATA),
			ID(APP_CLK_PM_EN),
			ID(APPS_PM_VF_XMT_PME),
			ID(APPS_PM_XMT_PME),
			ID(APPS_PM_XMT_TURNOFF),
			ID(APP_UNLOCK_MSG),
			ID(APP_READY_ENTR_L23),
			ID(APP_REQ_ENTR_L1),
			ID(APP_REQ_EXIT_L1),
			ID(CFG_PWR_BUDGET_DATA_REG),
			ID(CFG_PWR_BUDGET_FUNC_NUM),
			ID(CFG_PWR_BUDGET_VALID),
			ID(APP_XFER_PENDING),
			ID(APP_HDR_LOG),
			ID(APP_HDR_VALID),
			ID(APP_ERR_ADVISORY),
			ID(APP_ERR_BUS),
			ID(APP_ERR_FUNC_NUM),
			ID(APP_ERR_VFUNC_ACTIVE),
			ID(APP_ERR_VFUNC_NUM),
			ID(APP_LTR_MSG_FUNC_NUM),
			ID(APP_LTR_MSG_LATENCY),
			ID(APP_LTR_MSG_REQ),
			ID(APP_FLR_PF_DONE),
			ID(APP_FLR_VF_DONE),
			ID(APP_OBFF_CPU_ACTIVE_MSG_REQ),
			ID(APP_OBFF_IDLE_MSG_REQ),
			ID(APP_OBFF_OBFF_MSG_REQ),
			ID(APP_RAS_DES_SD_HOLD_LTSSM),
			ID(DIAG_CTRL_BUS),
			ID(DYN_DEBUG_INFO_SEL),
			ID(PHY_MAC_DIRFEEDBACK),
			ID(PHY_MAC_FOMFEEDBACK),
			ID(PHY_MAC_LOCALFS),
			ID(PHY_MAC_LOCALLF),
			ID(PHY_MAC_LOCAL_TX_COEF_VALID),
			ID(PHY_MAC_LOCAL_TX_PSET_COEF),
			ID(PHY_MAC_PHYSTATUS),
			ID(PHY_MAC_RXDATA),
			ID(PHY_MAC_RXDATAK),
			ID(PHY_MAC_RXDATAVALID),
			ID(PHY_MAC_RXELECIDLE),
			ID(PHY_MAC_RXSTARTBLOCK),
			ID(PHY_MAC_RXSTATUS),
			ID(PHY_MAC_RXSYNCHEADER),
			ID(PHY_MAC_RXVALID),
			ID(PNP_RAM_RD_DATA),
			ID(RETRYRAM_XDLH_DATA),
			ID(TPH_RD_DATA_VALID),
			ID(TPH_RAM_RD_DATA),
			ID(RAM_TEST_EN),
			ID(RAM_TEST_ADDRH),
			ID(RETRY_TEST_DATA_EN),
			ID(RAM_TEST_MODE_N),
			ID(TEST_MODE_N),
			ID(TEST_RST_N),
			ID(TEST_SE_N)},
		       {ID(USER_RST_N),
			ID(TRAINING_RST_N),
			ID(PHY_RST_N),
			ID(SMLH_LINK_UP),
			ID(RDLH_LINK_UP),
			ID(SMLH_LTSSM_STATE),
			ID(CFG_2ND_RESET),
			ID(LINK_REQ_RST),
			ID(CFG_VF_BME),
			ID(SMLH_REQ_RST),
			ID(AXIS_MASTER0_TDATA),
			ID(AXIS_MASTER0_TKEEP),
			ID(AXIS_MASTER0_TLAST),
			ID(AXIS_MASTER0_TUSER),
			ID(AXIS_MASTER0_TVALID),
			ID(CORE_AVL_NP_CNT),
			ID(CORE_AVL_P_CNT),
			ID(AXIS_MASTER1_TDATA),
			ID(AXIS_MASTER1_TKEEP),
			ID(AXIS_MASTER1_TUSER),
			ID(AXIS_MASTER1_TVALID),
			ID(AXIS_SLAVE0_TREADY),
			ID(AXIS_SLAVE1_TREADY),
			ID(AXIS_SLAVE2_TREADY),
			ID(RADM_CPL_TIMEOUT),
			ID(RADM_TIMEOUT_CPL_ATTR),
			ID(RADM_TIMEOUT_CPL_LEN),
			ID(RADM_TIMEOUT_CPL_TAG),
			ID(RADM_TIMEOUT_CPL_TC),
			ID(RADM_TIMEOUT_FUNC_NUM),
			ID(RADM_TIMEOUT_VFUNC_ACTIVE),
			ID(RADM_TIMEOUT_VFUNC_NUM),
			ID(LBC_DBI_ACK),
			ID(LBC_DBI_DOUT),
			ID(SEDO),
			ID(SEDO_EN),
			ID(CFG_INT_DISABLE),
			ID(INT_GRT),
			ID(CFG_MSI_EN),
			ID(CFG_MSI_MASK_UPDATE),
			ID(CFG_MULTI_MSI_EN),
			ID(CFG_VF_MSI_EN),
			ID(CFG_VF_MULTI_MSI_EN),
			ID(VEN_MSI_GRANT),
			ID(CFG_MSIX_EN),
			ID(CFG_MSIX_FUNC_MASK),
			ID(CFG_VF_MSIX_EN),
			ID(CFG_VF_MSIX_FUNC_MASK),
			ID(CFG_BW_MGT_MSI),
			ID(CFG_LINK_AUTO_BW_MSI),
			ID(CFG_PME_MSI),
			ID(CFG_BW_MGT_INT),
			ID(CFG_LINK_AUTO_BW_INT),
			ID(CFG_LINK_EQ_REQ_INT),
			ID(CFG_PME_INT),
			ID(CFG_NF_ERR_RPT_EN),
			ID(CFG_NO_SNOOP_EN),
			ID(CFG_OBFF_EN),
			ID(CFG_PBUS_DEV_NUM),
			ID(CFG_PBUS_NUM),
			ID(CFG_MEM_SPACE_EN),
			ID(CFG_EXT_TAG_EN),
			ID(CFG_F_ERR_RPT_EN),
			ID(CFG_ARI_FWD_EN),
			ID(CFG_ATOMIC_EGRESS_BLOCK),
			ID(CFG_ATOMIC_REQ_EN),
			ID(CFG_BUS_MASTER_EN),
			ID(CFG_COR_ERR_RPT_EN),
			ID(CFG_CRS_SW_VIS_EN),
			ID(CFG_MAX_PAYLOAD_SIZE),
			ID(CFG_MAX_RD_REQ_SIZE),
			ID(CFG_VF_EN),
			ID(CFG_TC_ENABLE),
			ID(CFG_RCB),
			ID(CFG_REG_SERREN),
			ID(CFG_RELAX_ORDER_EN),
			ID(RBAR_CTRL_UPDATE),
			ID(AUX_PM_EN),
			ID(PM_DSTATE),
			ID(PM_MASTER_STATE),
			ID(PM_PME_EN),
			ID(PM_SLAVE_STATE),
			ID(PM_STATUS),
			ID(PM_VF_DSTATE),
			ID(PM_VF_PME_EN),
			ID(PM_VF_STATUS),
			ID(PM_XTLH_BLOCK_TLP),
			ID(DPA_SUBSTATE_UPDATE),
			ID(WAKE),
			ID(CFG_PWR_BUDGET_DATA_SEL_REG),
			ID(CFG_PWR_BUDGET_SEL),
			ID(CFG_SEND_COR_ERR),
			ID(CFG_SEND_F_ERR),
			ID(CFG_SEND_NF_ERR),
			ID(CFG_AER_RC_ERR_INT),
			ID(CFG_AER_RC_ERR_MSI),
			ID(CFG_SYS_ERR_RC),
			ID(APP_LTR_MSG_GRANT),
			ID(CFG_LTR_M_EN),
			ID(CFG_DISABLE_LTR_CLR_MSG),
			ID(CFG_FLR_PF_ACTIVE),
			ID(CFG_FLR_VF_ACTIVE),
			ID(CFG_START_VFI),
			ID(CFG_NUM_VF),
			ID(APP_OBFF_MSG_GRANT),
			ID(MSG_RCVD),
			ID(MSG_RCVD_DATA),
			ID(MSG_RCVD_TYPE),
			ID(DEBUG_INFO_MUX),
			ID(CFG_IDO_CPL_EN),
			ID(CFG_IDO_REQ_EN),
			ID(XADM_CPLD_CDTS),
			ID(XADM_CPLH_CDTS),
			ID(XADM_NPD_CDTS),
			ID(XADM_NPH_CDTS),
			ID(XADM_PD_CDTS),
			ID(XADM_PH_CDTS),
			ID(RADM_Q_NOT_EMPTY),
			ID(RADM_QOVERFLOW),
			ID(MAC_PHY_BLOCKALIGNCONTROL),
			ID(MAC_PHY_DIRCHANGE),
			ID(MAC_PHY_FS),
			ID(MAC_PHY_GETLOCAL_PSET_COEF),
			ID(MAC_PHY_INVALID_REQ),
			ID(MAC_PHY_LF),
			ID(MAC_PHY_LOCAL_PSET_INDEX),
			ID(MAC_PHY_POWERDOWN),
			ID(MAC_PHY_RATE),
			ID(MAC_PHY_RXEQEVAL),
			ID(MAC_PHY_RXEQINPROGRESS),
			ID(MAC_PHY_RXPOLARITY),
			ID(MAC_PHY_RXPRESETHINT),
			ID(MAC_PHY_TXCOMPLIANCE),
			ID(MAC_PHY_TXDATA),
			ID(MAC_PHY_TXDATAK),
			ID(MAC_PHY_TXDATAVALID),
			ID(MAC_PHY_TXDEEMPH),
			ID(MAC_PHY_TXDETECTRX_LOOPBACK),
			ID(MAC_PHY_TXELECIDLE_H),
			ID(MAC_PHY_TXELECIDLE_L),
			ID(MAC_PHY_TXMARGIN),
			ID(MAC_PHY_TXSTARTBLOCK),
			ID(MAC_PHY_TXSWING),
			ID(MAC_PHY_TXSYNCHEADER),
			ID(PNP_RAM_RD_ADDR),
			ID(PNP_RAM_RD_EN),
			ID(PNP_RAM_WR_ADDR),
			ID(PNP_RAM_WR_DATA),
			ID(PNP_RAM_WR_EN),
			ID(XDLH_RETRYRAM_ADDR),
			ID(XDLH_RETRYRAM_DATA),
			ID(XDLH_RETRYRAM_EN),
			ID(XDLH_RETRYRAM_WE),
			ID(CFG_PF_TPH_ST_MODE),
			ID(CFG_TPH_REQ_EN),
			ID(CFG_VF_TPH_REQ_EN),
			ID(CFG_VF_TPH_ST_MODE),
			ID(TPH_RAM_ADDR),
			ID(TPH_RAM_FUNC_NUM),
			ID(TPH_RAM_FUNC_ACTIVE),
			ID(TPH_RAM_WR_BYTE_EN),
			ID(TPH_RAM_WR_DATA),
			ID(TPH_RAM_WR_EN)},
		       false);
	ct->setup_type(ID(GTP_PPLL),
		       {ID(CLKIN1),	 ID(CLKIN2),	  ID(CLKFB),	     ID(CLKIN_SEL),   ID(CLKOUT0_SYN), ID(CLKOUT1_SYN), ID(CLKOUT2_SYN),
			ID(CLKOUT3_SYN), ID(CLKOUT4_SYN), ID(CLKOUTPHY_SYN), ID(CLKOUTF_SYN), ID(PLL_PWD),     ID(RST),		ID(APB_CLK),
			ID(APB_RST_N),	 ID(APB_ADDR),	  ID(APB_SEL),	     ID(APB_EN),      ID(APB_WRITE),   ID(APB_WDATA)},
		       {ID(CLKOUT0), ID(CLKOUT0N), ID(CLKOUT1), ID(CLKOUT1N), ID(CLKOUT2), ID(CLKOUT2N), ID(CLKOUT3), ID(CLKOUT3N), ID(CLKOUT4),
			ID(CLKOUTPHY), ID(CLKOUTPHYN), ID(CLKOUTF), ID(CLKOUTFN), ID(LOCK), ID(APB_RDATA), ID(APB_READY)},
		       false);
	ct->setup_type(ID(GTP_PPLL_DFT),
		       {ID(CLKIN1),	 ID(CLKIN2),	  ID(CLKFB),	     ID(CLKIN_SEL),   ID(CLKOUT0_SYN), ID(CLKOUT1_SYN), ID(CLKOUT2_SYN),
			ID(CLKOUT3_SYN), ID(CLKOUT4_SYN), ID(CLKOUTPHY_SYN), ID(CLKOUTF_SYN), ID(PLL_PWD),     ID(RST),		ID(APB_CLK),
			ID(APB_RST_N),	 ID(APB_ADDR),	  ID(APB_SEL),	     ID(APB_EN),      ID(APB_WRITE),   ID(APB_WDATA)},
		       {ID(PFDTOP_CLK_TEST), ID(CLKOUT0), ID(CLKOUT0N), ID(CLKOUT1), ID(CLKOUT1N), ID(CLKOUT2), ID(CLKOUT2N), ID(CLKOUT3),
			ID(CLKOUT3N), ID(CLKOUT4), ID(CLKOUTPHY), ID(CLKOUTPHYN), ID(CLKOUTF), ID(CLKOUTFN), ID(LOCK), ID(APB_RDATA), ID(APB_READY)},
		       false);
	ct->setup_type(ID(GTP_RAM32X1DP), {ID(DI), ID(RADDR), ID(WADDR), ID(WCLK), ID(WE)}, {ID(DO)}, false);
	ct->setup_type(ID(GTP_RAM32X1SP), {ID(DI), ID(ADDR), ID(WCLK), ID(WE)}, {ID(DO)}, false);
	ct->setup_type(ID(GTP_RAM32X2DP), {ID(DI), ID(RADDR), ID(WADDR), ID(WCLK), ID(WE)}, {ID(DO)}, false);
	ct->setup_type(ID(GTP_RAM32X2SP), {ID(DI), ID(ADDR), ID(WCLK), ID(WE)}, {ID(DO)}, false);
	ct->setup_type(ID(GTP_RAM32X2X4), {ID(DI0), ID(DI1), ID(DI2), ID(DI3), ID(ADDR0), ID(ADDR1), ID(ADDR2), ID(ADDR3), ID(WCLK), ID(WE)},
		       {ID(DO0), ID(DO1), ID(DO2), ID(DO3)}, false);
	ct->setup_type(ID(GTP_RAM64X1DP), {ID(DI), ID(RADDR), ID(WADDR), ID(WCLK), ID(WE)}, {ID(DO)}, false);
	ct->setup_type(ID(GTP_RAM64X1SP), {ID(DI), ID(ADDR), ID(WCLK), ID(WE)}, {ID(DO)}, false);
	ct->setup_type(ID(GTP_RAM64X1X4), {ID(DI0), ID(DI1), ID(DI2), ID(DI3), ID(ADDR0), ID(ADDR1), ID(ADDR2), ID(ADDR3), ID(WCLK), ID(WE)},
		       {ID(DO0), ID(DO1), ID(DO2), ID(DO3)}, false);
	ct->setup_type(ID(GTP_RAM128X1DP), {ID(DI), ID(RADDR), ID(WADDR), ID(WCLK), ID(WE)}, {ID(DO)}, false);
	ct->setup_type(ID(GTP_RAM128X1SP), {ID(DI), ID(ADDR), ID(WCLK), ID(WE)}, {ID(DO)}, false);
	ct->setup_type(ID(GTP_RAM256X1SP), {ID(DI), ID(ADDR), ID(WCLK), ID(WE)}, {ID(DO)}, false);
	ct->setup_type(ID(GTP_RES_CAL_E1), {ID(PCODE_IN), ID(NCODE_IN), ID(SAMPLE_IN), ID(EN), ID(CODE_SEL), ID(RST_N)},
		       {ID(PCODE_OUT), ID(NCODE_OUT), ID(CAL_DONE)}, false);
	ct->setup_type(ID(GTP_RES_CAL_E1_DFT), {ID(PCODE_IN), ID(NCODE_IN), ID(SAMPLE_IN), ID(EN), ID(CODE_SEL), ID(RST_N)},
		       {ID(PCODE_OUT), ID(NCODE_OUT), ID(CAL_DONE)}, false);
	ct->setup_type(ID(GTP_RES_CAL_E2), {ID(PCODE_IN), ID(NCODE_IN), ID(SAMPLE_IN), ID(EN), ID(CODE_SEL), ID(RST_N)},
		       {ID(PCODE_OUT), ID(NCODE_OUT), ID(CAL_DONE)}, false);
	ct->setup_type(ID(GTP_ROM32X1), {ID(I0), ID(I1), ID(I2), ID(I3), ID(I4)}, {ID(Z)}, false);
	ct->setup_type(ID(GTP_ROM32X2), {ID(I0), ID(I1), ID(I2), ID(I3), ID(I4)}, {ID(Z)}, false);
	ct->setup_type(ID(GTP_ROM64X1), {ID(I0), ID(I1), ID(I2), ID(I3), ID(I4), ID(I5)}, {ID(Z)}, false);
	ct->setup_type(ID(GTP_ROM128X1), {ID(I0), ID(I1), ID(I2), ID(I3), ID(I4), ID(I5), ID(I6)}, {ID(Z)}, false);
	ct->setup_type(ID(GTP_ROM256X1), {ID(I0), ID(I1), ID(I2), ID(I3), ID(I4), ID(I5), ID(I6), ID(I7)}, {ID(Z)}, false);
	ct->setup_type(
	  ID(GTP_SCANCHAIN_E1), {ID(TCK), ID(TDI), ID(TMS), ID(TDO_USER)},
	  {ID(TDO), ID(CAPDR), ID(SHFTDR), ID(UPDR), ID(JCLK), ID(RST), ID(JRTI), ID(FLG_USER), ID(TCK_USER), ID(TDI_USER), ID(TMS_USER)}, false);
	ct->setup_type(ID(GTP_START_E1), {ID(CLK), ID(GOE), ID(GRS_N), ID(GWE)}, {ID(WAKEUP_OVER)}, false);
	ct->setup_type(ID(GTP_UDID), {ID(DI), ID(LOAD), ID(SE), ID(CLK)}, {ID(DO)}, false);
	ct->setup_type(ID(GTP_ZERO), {}, {ID(Z)}, false);
	ct->setup_type(ID(GTP_ZEROHOLDDELAY), {ID(DI)}, {ID(DO)}, false);
}


// 3) 缓存：必须在使用它们的函数之前声明（否则会 undeclared）
static dict<TTKey, uint64_t> tt_cache;
static dict<PackKey, PackInfo>   pack_cache;
static dict<PackKeyU, PackInfo> pack_cache_u; // 无序输出缓存

bool using_internel_lut_type = false;	//默认不使用内部的lut结构，采用GTP_LUTi的形式
//-------------------------------
// functions declare here
bool MapperMain(Module *module);
bool MapperInit(Module *module);
void SetPangoCellTypes(CellTypes *);
bool CheckCellWidth(Module *module);
bool GetPrimeInputOuput(Module *module, pool<SigBit> &inputs, pool<SigBit> &outputs);
bool GenerateCuts(Module *module);
bool TraverseFWD(Module *module, const pool<SigBit> &, dict<SigBit, pool<SigBit>> &);
bool ConeToLUTs(Module *module, dict<SigBit, pool<SigBit>> &bit2cut);
void GlobalDualCutMapping(Module *module, const pool<SigBit> &prime_inputs, const pool<SigBit> &prime_outputs, dict<SigBit, pool<SigBit>> &bit2cut); //向后遍历
float GetEstimatedFanout(SigBit bit);

pool<Cell *> GetReaders(Cell *cell, RTLIL::IdString port = RTLIL::IdString());



bool IsNOT(Cell *cell)
{
	if (cell->type != ID($not) && cell->type != ID($_NOT_))
		return false;
	return true;
}
bool IsAND(Cell *cell)
{
	if (cell->type != ID($and) && cell->type != ID($_AND_))
		return false;
	return true;
}
bool IsOR(Cell *cell)
{
	if (cell->type != ID($or) && cell->type != ID($_OR_))
		return false;
	return true;
}
bool IsXOR(Cell *cell)
{
	if (cell->type != ID($xor) && cell->type != ID($_XOR_))
		return false;
	return true;
}
bool IsMUX(Cell *cell)
{
	if (cell->type != ID($mux) && cell->type != ID($_MUX_))
		return false;
	return true;
}

int IsGTP_LUT(Cell *cell)
{
	const char *type_str = cell->type.c_str();
	if (0 == strncmp(type_str, "\\GTP_LUT", 8)) {
		if (strlen(cell->type.c_str()) == 8 + 1) {
			int size = type_str[8] - '1';
			if ((size < 0 || size > 6)) {
				return 0;
			}
			return size;
		}
	}
	return 0;
}

bool IsGTP_LUT6D(Cell *cell)
{
	if (cell->type != ID(GTP_LUT6D))
		return false;
	return true;
}

bool IsGTP(Cell *cell) { return cell->type.begins_with("\\GTP_"); } //cell是否以"GTP开头"
bool IsCombinationalGate(Cell *cell) { return IsAND(cell) || IsOR(cell) || IsNOT(cell) || IsMUX(cell) || IsXOR(cell); }
bool IsCombinationalCell(Cell *cell)
{
	return IsAND(cell) || IsOR(cell) || IsNOT(cell) || IsMUX(cell) || IsXOR(cell) || IsGTP_LUT(cell) || IsGTP_LUT6D(cell);
}

// only return this first sigbit connect to cell
//读取cell的输入输出端口
SigBit GetCellOutput(Cell *cell)
{
	log_assert(cell && cell2bits.count(cell));
	auto &bits = cell2bits[cell];
	return bits[0];
}
void GetCellInputsSet(Cell *cell, pool<SigBit> &inputs)
{
	log_assert(cell && inputs.empty() && cell2bits.count(cell));
	auto &bits = cell2bits[cell];
	int offset = 1;
	// not support GTP_LUT6D now
	// if(cell is dual output)
	// offset=2
	for (auto it = bits.begin() + offset; it != bits.end(); ++it) {
		inputs.insert(*it);
	}
}
void GetCellInputsVector(Cell *cell, vector<SigBit> &inputs)
{
	log_assert(cell && inputs.empty() && cell2bits.count(cell));
	auto &bits = cell2bits[cell];
	int offset = 1;
	// not support GTP_LUT6D now
	// if(cell is dual output)
	// offset=2
	for (auto it = bits.begin() + offset; it != bits.end(); ++it) {
		inputs.push_back(*it);
	}
}



//得到某个端口被哪些cell读取
pool<Cell *> GetReaders(Cell *cell, RTLIL::IdString port)
{
	pool<Cell *> ret;
	log_assert(cell && !port.empty() && cell->connections().count(port));
	SigSpec sig = cell->getPort(port);
	sig = sigmap(sig);
	for (int i = 0; i < sig.size(); i++) {
		SigBit bit = sig[i];
		vector<Cell *> readers = bit2reader[bit];
		for (size_t i = 0; i < readers.size(); i++) {
			ret.insert(readers[i]);
		}
	}
	return ret;
}

// Primie input and output not means the netlist input/output.
// It is the input of first gate which have no GTP driver,若某个组合门的输入来自寄存器、输入端口或常量（而不是其他组合门），则它是 Prime Input。
// or the output which have not combinational gate reader,若某个组合门的输出信号没有被其他组合门读取（比如进入寄存器或输出端口），则它是 Prime Output。
//返回类似于网络边界的信号集合
bool GetPrimeInputOuput(Module *module, pool<SigBit> &inputs, pool<SigBit> &outputs)
{
	for (auto &cell_iter : module->cells_) {
		Cell *cell = cell_iter.second;
		if (!cell || !IsCombinationalGate(cell)) // only connsider the prime input and output connect to the combinational gate
		{
			continue;
		}
		for (auto &conn : cell->connections()) {
			IdString portname = conn.first;
			RTLIL::SigSpec sig = sigmap(conn.second);
			if (yosys_celltypes.cell_output(cell->type, portname)) { //使用 Yosys 的 cell 类型数据库，判断这个端口是不是输出端
				pool<Cell *> readers = GetReaders(cell, portname); //找出该输出信号被哪些 cell 读取
				for (Cell *reader : readers) {
					if (!IsCombinationalGate(reader)) { //情况 A：输出被非组合单元读取（例如寄存器、I/O、GTP）
						outputs.insert(sig[0]);
						break;
					}
				}
				if (readers.size() < 1) {//情况 B：没有任何 reader，视为一个原始输出端
					outputs.insert(sig[0]);
				}
			} else {
				for (int i = 0; i < sig.size(); i++) { //处理输入端口（检测 Prime Input）
					SigBit bit = sig[i];
					Cell *drv = bit2driver.count(bit) ? bit2driver[bit] : nullptr; //bit2driver 是一个 映射表，把每个信号位 SigBit 映射到驱动它的单元 Cell*
					if (!drv || !IsCombinationalGate(drv)) {
						inputs.insert(bit);
						break;
					}
				}
			}
		}
	}
	return true;
}

// return all combinational gates in module
void GetGates(Module *module, pool<Cell *> &gates)
{
	gates.clear();
	for (auto &cell_iter : module->cells_) {
		Cell *cell = cell_iter.second;
		if (IsCombinationalGate(cell)) {
			gates.insert(cell);
		}
	}
}

void GetTopoSortedGates(Module *module, vector<Cell *> &gates) //对电路的 组合逻辑门 进行 拓扑排序
{
	gates.clear(); //清空输出结果 gates
	pool<SigBit> prime_inputs;
	pool<SigBit> prime_outputs;
	GetPrimeInputOuput(module, prime_inputs, prime_outputs); //调用之前的函数 GetPrimeInputOuput
	dict<Cell *, size_t> indegree; //定义cell 入度 字典
	pool<Cell *> visited;
	queue<Cell *> zero_indegree_nodes;
	for (auto &it : cell2bits) { //计算每个 Cell 的入度
		Cell *cell = it.first;
		log_assert(it.second.size() > 0);
		indegree[cell] = it.second.size() - 1; // the first is output bit, 此处认为只有一个输出
		if (!IsCombinationalGate(cell)) { // 跳过非组合逻辑门
			continue;
		}
		// 对每个输入信号 b：
		//如果它没有驱动单元（drv == nullptr）或者驱动它的不是组合逻辑门，	
		//那就不算依赖（因为这是模块输入）；
		//所以把入度减 1。
		vector<SigBit> inputs;
		GetCellInputsVector(cell, inputs); //
		for (auto b : inputs) {
			Cell *drv = bit2driver[b];
			if (!drv || !IsCombinationalGate(drv)) {
				indegree[cell]--;
			}
		}
		if (indegree[cell] == 0) {
			zero_indegree_nodes.push(cell); //如果一个门入入度为零，它可以最早被计算
		}
	}
	// BFS，队列实现，先进先出
	while (!zero_indegree_nodes.empty()) {
		Cell *current = zero_indegree_nodes.front();
		zero_indegree_nodes.pop();
		if (!IsCombinationalGate(current) || visited.find(current) != visited.end()) {
			continue;
		}
		gates.push_back(current);
		visited.insert(current); //将当前门加入拓扑序列
		auto rds = GetReaders(current, ID(Y)); // combination gate output pin are Y，找出所有读取了当前门输出端口 Y 的下一级门
		for (Cell *neighbor : rds) {
			if (!IsCombinationalGate(current)) {//此处current换为neighbor是否更好
				continue;
			}
			if (visited.count(neighbor)) {
				log_error("toposort found loop, cell %s reader %s\n", current->name.c_str(), neighbor->name.c_str());
			}
			if (--indegree[neighbor] == 0) // update indegree
			{
				zero_indegree_nodes.push(neighbor);//压入0入度队列
			}
		}
	}
}

//将经过 Yosys 前端处理的电路（RTLIL::Module）拿来，执行相应任务
bool MapperMain(Module *module)
{
	CheckCellWidth(module);	 //检查每个 cell 的输入输出宽度是否正确
	vector<Cell *> gates;
	GetTopoSortedGates(module, gates); //对模块内的组合逻辑门进行拓扑排序 
	GenerateCuts(module);	 //生成割，包括K_single和K_dual单输出切割
	pool<SigBit> prime_inputs;
	pool<SigBit> prime_outputs;
	GetPrimeInputOuput(module, prime_inputs, prime_outputs);// 获得组合逻辑PI, PO
	log_debug("found %ld prime input and %ld prime output\n", prime_inputs.size(), prime_outputs.size());
	// init fanout, oedges(v)
	for (auto &p : bit2reader) {	//初始化每个信号的扇出估计值
		bit2fanout_est[p.first] = p.second.size();
	}
	dict<SigBit, pool<SigBit>> bit2cut; //维护了每次迭代后的最优cut
	//但是输出信号到输入信号的映射，但是没有双输出逻辑，需要进行额外判断

	for (cur_interation = 0; cur_interation < MAX_INTERATIONS; cur_interation++) {
		bit2cut.clear();
		TraverseFWD(module, prime_inputs, bit2cut); 
		GlobalDualCutMapping(module, prime_inputs, prime_outputs, bit2cut); //反向遍历选取节点包含双输出的最佳切割
		log_debug("iteration = %ld  cut_num = %ld\n", cur_interation, bit2cut.size());
		if (best_bit2cut.size() == 0 || bit2cut.size() < best_bit2cut.size()) {
			best_bit2cut = bit2cut;		//当前的LUT数量减小，则更新最优cut
			best_Cell2Cell_Matched = Cell2Cell_Matched;
			best_dual_cell2cuts = dual_cell2cuts;
		}

		if (cur_interation == 0) {
			function<void(Cell *, float)> MarkODepth = [&](Cell *cell, float ODepth) {
				if (!cell || !IsCombinationalGate(cell)) {
					return;
				}
				if (cell2OptDepth.count(cell) && cell2OptDepth[cell] >= ODepth) {
					return;
				}
				cell2OptDepth[cell] = ODepth;
				pool<SigBit> inputs;
				GetCellInputsSet(cell, inputs);
				for (auto bit : inputs) {
					Cell *drv = bit2driver.count(bit) ? bit2driver[bit] : nullptr;
					if (!drv) {
						continue;
					}
					MarkODepth(drv, ODepth);
				}
			};
			// the first interation depth is the optimal mapping depth
			for (auto it = gates.rbegin(); it != gates.rend(); ++it) {
				Cell *cell = *it;
				SigBit bit = GetCellOutput(cell);
				Cell *drv = bit2driver.count(bit) ? bit2driver[bit] : nullptr;
				if (!drv || !prime_outputs.count(bit)) {
					continue;
				}
				MarkODepth(drv, bit2depth[bit]);
			}
		}
	}
	log_debug("Map cut to GTP_LUT\n");
	ConeToLUTs(module, best_bit2cut);
	return true;
}

// -----------------------
bool MapperInit(Module *module)
{
	log_debug("Pango init\n");
	SetPangoCellTypes(&yosys_celltypes);

	best_bit2cut.clear();
	cur_interation = 0;
	bit2driver.clear();
	bit2reader.clear();
	cell2bits.clear();

	cell2OptDepth.clear();
	bit2height.clear();
	bit2depth.clear();
	bit2af.clear();
	bit2fanout_est.clear();
	cell2K_single_cuts.clear();
	cell2K_dual_cuts.clear();
	sigmap.set(module);
	return true;
}

/*
specify port dirction of each cell for yosys_celltypes/modwalker to
delcare the input and output pin name of gtp cell
after that, using yosys_celltypes.cell_output(cell->type,portname) to get port direction
*/

// generate all cut rooted on cell output
// save it to cell2cuts
// 对单个逻辑单元（cell）生成所有以该单元输出为根（rooted on cell output）的 K-feasible cuts，
// 并将每个 cut（输入信号集合）及其对应的 cone（节点集合）存入 cell2cuts[cell] 中
bool Generate_K_Cuts(Cell *cell) // 只用于生成初始切割，包括K_single和K_dual cut的生成
{
	if (!IsCombinationalGate(cell)) {
		return false;
	}
	dict<pool<SigBit>, pool<Cell *>> &cuts = cell2K_single_cuts[cell]; //被cut引用，同时更新
	dict<pool<SigBit>, pool<Cell *>> &cuts1 = cell2K_dual_cuts[cell];
	//每个 cell 对应一个字典 cuts，
	//这个字典的 key 是 cut 的输入信号集合（pool<SigBit>），
	//value 是 cone 内包含的所有 cell 节点（pool<Cell*>）
	pool<SigBit> default_cut;
	GetCellInputsSet(cell, default_cut);
	pool<Cell *> cone;
	cone.insert(cell);
	cuts[default_cut] = cone;  //由当前节点自身组成的 cone，输入边界是它的直接输入信号集合
	cuts1[default_cut] = cone;
	vector<pool<SigBit>> tmp_cuts;  //一个临时队列，存放当前 cell 的所有候选 cuts
	tmp_cuts.push_back(default_cut);  //初始化时只有一个 cut：default_cut
	for (size_t i = 0; i < MAX_CUT_SIZE_PRE_CELL && i < tmp_cuts.size(); ++i) {
		pool<SigBit> cut = tmp_cuts[i];
		if (cut.size() > I_single) {
			continue; //不能满足K-feasible的跳过
		}
		for (SigBit &cur_bit : cut) {
			pool<SigBit> ncut = cut;
			Cell *drv = bit2driver.count(cur_bit) ? bit2driver[cur_bit] : nullptr; //获得cur_bit的驱动单元
			if (!drv || !IsCombinationalGate(drv)) { //没有驱动单元，或者驱动单元不是组合逻辑单元，则跳过
				continue;
			}
			ncut.erase(cur_bit); //在当前 cut 中移除 cur_bit
			pool<SigBit> tinputs; //临时变量，存放 drv 的输入信号集合
			GetCellInputsSet(drv, tinputs); //获得 drv 的输入信号集合
			//将 drv 的输入信号集合加入到 ncut 中，形成一个新的 cut
			ncut.insert(tinputs.begin(), tinputs.end()); //ncut = (cut - {cur_bit}) U inputs(drv)
			//检查新的 cut 是否满足 K-feasible 的要求

			if (ncut.size() > I_single) {	//
				continue;
			}
			if (cuts.count(ncut)) {
				continue;
			}
			cuts.insert(ncut); //将ncut插入cuts中
			tmp_cuts.push_back(ncut); //将新的 cut 加入到临时队列中，继续进行扩展
			pool<Cell *> ncone = cuts[cut]; //获得当前 cut 对应的 cone
			ncone.insert(drv); //将 drv 单元加入到 cone 中
			cuts[ncut] = ncone; //将新的 cut 和对应的 cone 存入 cuts 中
			if(ncut.size() <= I_dual) {
				cuts1.insert(ncut); //将ncut插入cuts1中
				cuts1[ncut] = ncone; //将新的 cut 和对应的 cone 存入 cuts 中

			}
		}
	}
	log_debug("cell %s has %ld cuts\n", cell->name.c_str(), tmp_cuts.size()); //打印当前 cell 生成的所有 cuts 数量
	return true;
}

bool GenerateCuts(Module *module)
{
	pool<Cell *> cells;
	GetGates(module, cells); // generate cuts for all combinational gates
	for (Cell *cell : cells) {
		Generate_K_Cuts(cell);
	}
	return true;
}

bool GetBest_K_single_Cut(Cell *cell, pool<SigBit> &cut_selected) // 获得一个Cell的最佳 K_single cut
{
	cut_selected.clear();

	const dict<pool<SigBit>, pool<Cell *>> &cuts = cell2K_single_cuts[cell];
	log_assert(cuts.size() > 0);

	if (cuts.size() == 1) {
		cut_selected = cuts.begin()->first;
		return cut_selected.size() > 0;
	}

	const float eps = 0.01f;

	// 记录全局最小 af（仅用于兜底/调试）
	float min_af = 1e9;
	pool<SigBit> min_af_cut;

	// 兜底策略：全体 cut 中选择“最浅 cut”（depth 最小；depth 相同选 af 最小）
	float best_fallback_depth = 1e9;
	float best_fallback_af = 1e9;
	pool<SigBit> best_fallback_cut;

	// 第0轮：depth 优先，depth 相同选 af 更小
	float selected_depth = 1e9;
	float selected_af = 1e9;

	// 迭代>0：在满足深度预算的 cut 中选 af 最小（平局可再选更浅）
	bool found_feasible = false;
	float best_feasible_af = 1e9;
	float best_feasible_depth = 1e9;
	pool<SigBit> best_feasible_cut;

	SigBit outbit;
	float depth_limit = 0.0f; // 约束 cur_depth 的上界（针对 cut 输入最大深度）
	if (cur_interation != 0) {
		outbit = GetCellOutput(cell);

		// 关键口径：pred_out_depth = cur_depth + 1
		// 约束：pred_out_depth <= cell2OptDepth[cell] - bit2height[outbit]
		// => cur_depth <= cell2OptDepth[cell] - bit2height[outbit] - 1
		depth_limit = cell2OptDepth[cell] - bit2height[outbit] - 1.0f;
	}

	for (auto cutpair : cuts) {
		pool<SigBit> cur_cut = cutpair.first;
		float cur_depth = -1e9;
		float cur_af = 0.0f;

		for (auto &bit : cur_cut) {
			cur_depth = max(bit2depth[bit], cur_depth);
			cur_af += bit2af[bit];
		}

		// 记录 min_af_cut（调试/最终兜底）
		if (cur_af < min_af) {
			min_af = cur_af;
			min_af_cut = cur_cut;
		}

		// 记录 fallback：最浅 cut
		if (cur_depth < best_fallback_depth - eps ||
		    (abs(cur_depth - best_fallback_depth) < eps && cur_af < best_fallback_af)) {
			best_fallback_depth = cur_depth;
			best_fallback_af = cur_af;
			best_fallback_cut = cur_cut;
		}

		if (cur_interation == 0) {
			// depth-oriented：先 depth，再 af
			if (cur_depth < selected_depth - eps ||
			    (abs(cur_depth - selected_depth) < eps && cur_af < selected_af)) {
				cut_selected = cur_cut;
				selected_depth = cur_depth;
				selected_af = cur_af;
			}
		} else {
			// area recovery：先筛深度可行，再选最小 af
			if (cur_depth > depth_limit + eps)
				continue;

			if (!found_feasible ||
			    cur_af < best_feasible_af - eps ||
			    (abs(cur_af - best_feasible_af) < eps && cur_depth < best_feasible_depth)) {
				found_feasible = true;
				best_feasible_af = cur_af;
				best_feasible_depth = cur_depth;
				best_feasible_cut = cur_cut;
			}
		}
	}

	// 决策输出
	if (cur_interation != 0) {
		if (found_feasible) {
			cut_selected = best_feasible_cut;
		} else {
			log_warning("cell %s no feasible cut at interation %ld (depth_limit=%.2f), fallback to min-depth cut\n",
			            cell->name.c_str(), cur_interation, depth_limit);
			cut_selected = (best_fallback_cut.size() > 0) ? best_fallback_cut : min_af_cut;
		}
	} else {
		// 第0轮理论上不会空，但保底
		if (cut_selected.size() == 0) {
			log_warning("cell %s not selected any cut at interation %ld, fallback to min-depth cut\n",
			            cell->name.c_str(), cur_interation);
			cut_selected = (best_fallback_cut.size() > 0) ? best_fallback_cut : min_af_cut;
		}
	}

	return cut_selected.size() > 0;
}


bool GetBest_K_dual_Cut(Cell *cell, pool<SigBit> &cut_selected) // 获得一个Cell的最佳 K_dual cut
{
	cut_selected.clear();

	const dict<pool<SigBit>, pool<Cell *>> &cuts = cell2K_dual_cuts[cell];
	log_assert(cuts.size() > 0);

	if (cuts.size() == 1) {
		cut_selected = cuts.begin()->first;
		return cut_selected.size() > 0;
	}

	const float eps = 0.01f;

	// 记录全局最小 af（仅用于兜底/调试）
	float min_af = 1e9;
	pool<SigBit> min_af_cut;

	// 兜底策略：全体 cut 中选择“最浅 cut”（depth 最小；depth 相同选 af 最小）
	float best_fallback_depth = 1e9;
	float best_fallback_af = 1e9;
	pool<SigBit> best_fallback_cut;

	// 第0轮：depth 优先，depth 相同选 af 更小
	float selected_depth = 1e9;
	float selected_af = 1e9;

	// 迭代>0：在满足深度预算的 cut 中选 af 最小（平局可再选更浅）
	bool found_feasible = false;
	float best_feasible_af = 1e9;
	float best_feasible_depth = 1e9;
	pool<SigBit> best_feasible_cut;

	SigBit outbit;
	float depth_limit = 0.0f; // 约束 cur_depth 的上界（针对 cut 输入最大深度）
	if (cur_interation != 0) {
		outbit = GetCellOutput(cell);

		// 关键口径：pred_out_depth = cur_depth + 1
		// 约束：pred_out_depth <= cell2OptDepth[cell] - bit2height[outbit]
		// => cur_depth <= cell2OptDepth[cell] - bit2height[outbit] - 1
		//
		// 注意：这里仍然是“单 cell 输出口径”的深度预算。
		// 如果你的 dual-cut 需要按 dual-pair 两个输出共同预算来约束，
		// 那应在 pair 级别做 CutFeasible 判断，而不是这里单 cell 判断。
		depth_limit = cell2OptDepth[cell] - bit2height[outbit] - 1.0f;
	}

	for (auto cutpair : cuts) {
		pool<SigBit> cur_cut = cutpair.first;
		float cur_depth = -1e9;
		float cur_af = 0.0f;

		for (auto &bit : cur_cut) {
			cur_depth = max(bit2depth[bit], cur_depth);
			cur_af += bit2af[bit];
		}

		// 记录 min_af_cut（调试/最终兜底）
		if (cur_af < min_af) {
			min_af = cur_af;
			min_af_cut = cur_cut;
		}

		// 记录 fallback：最浅 cut
		if (cur_depth < best_fallback_depth - eps ||
		    (abs(cur_depth - best_fallback_depth) < eps && cur_af < best_fallback_af)) {
			best_fallback_depth = cur_depth;
			best_fallback_af = cur_af;
			best_fallback_cut = cur_cut;
		}

		if (cur_interation == 0) {
			// depth-oriented：先 depth，再 af
			if (cur_depth < selected_depth - eps ||
			    (abs(cur_depth - selected_depth) < eps && cur_af < selected_af)) {
				cut_selected = cur_cut;
				selected_depth = cur_depth;
				selected_af = cur_af;
			}
		} else {
			// area recovery：先筛深度可行，再选最小 af
			if (cur_depth > depth_limit + eps)
				continue;

			if (!found_feasible ||
			    cur_af < best_feasible_af - eps ||
			    (abs(cur_af - best_feasible_af) < eps && cur_depth < best_feasible_depth)) {
				found_feasible = true;
				best_feasible_af = cur_af;
				best_feasible_depth = cur_depth;
				best_feasible_cut = cur_cut;
			}
		}
	}

	// 决策输出
	if (cur_interation != 0) {
		if (found_feasible) {
			cut_selected = best_feasible_cut;
		} else {
			log_warning("cell %s no feasible dual cut at interation %ld (depth_limit=%.2f), fallback to min-depth cut\n",
			            cell->name.c_str(), cur_interation, depth_limit);
			cut_selected = (best_fallback_cut.size() > 0) ? best_fallback_cut : min_af_cut;
		}
	} else {
		// 第0轮理论上不会空，但保底
		if (cut_selected.size() == 0) {
			log_warning("cell %s not selected any dual cut at interation %ld, fallback to min-depth cut\n",
			            cell->name.c_str(), cur_interation);
			cut_selected = (best_fallback_cut.size() > 0) ? best_fallback_cut : min_af_cut;
		}
	}

	return cut_selected.size() > 0;
}


float GetEstimatedFanout(SigBit bit) // use both static and dynamic information to estimate fanout
{
	float alpha = 2.5;
	size_t fanout_est = bit2fanout_est[bit];
	size_t fanout = bit2reader[bit].size();
	float est = (fanout_est + alpha * fanout) / (1 + alpha);
	return est;
}

bool UpdateCutDepthAf(const pool<SigBit> &cut_selected, Cell *cell, SigBit outbit) //更新输出信号的深度和面积流
{
	float depth = 0;
	float af = 1;
	for (auto &bit : cut_selected) {
		af += bit2af[bit];
		depth = max(depth, bit2depth[bit]);
	}

	float fanout_est = GetEstimatedFanout(outbit);
	bit2depth[outbit] = depth + 1;
	bit2af[outbit] = af / fanout_est;

	return true;
}
//向前遍历
//前向传播还需考虑双输出切割的情况，面积流和深度的计算需要修改，需要对当前的Cell是否有dual_pair进行判断，若没有，则取最佳Ksingle cut更新。

bool UpdateCutDepthAf(const pool<SigBit> &cut_selected, Cell *cell, SigBit outbit1, SigBit outbit2) //更新输出信号的深度和面积流
{
	float depth = 0;
	float af = 1;
	for (auto &bit : cut_selected) {
		af += bit2af[bit];
		depth = max(depth, bit2depth[bit]);
	}
	float fanout_est1 = GetEstimatedFanout(outbit1);
	float fanout_est2 = GetEstimatedFanout(outbit2);
	bit2depth[outbit1] = bit2depth[outbit2] = depth + 1;
	bit2af[outbit1] = bit2af[outbit2] = af / ((fanout_est1 + fanout_est2) / 2);

	return true;
}


bool TraverseFWD(Module *module, const pool<SigBit> &prime_inputs, dict<SigBit, pool<SigBit>> &bit2cut) 
{	
	for (SigBit pi : prime_inputs) {
		bit2depth[pi] = 0.0;
		bit2af[pi] = 0.0;
	}
	
	vector<Cell *> gates;
	pool<Cell *> visited; //为双输出单元的另一个节点做标记，已不需要更新
	visited.clear();
	GetTopoSortedGates(module, gates);
	for (size_t i = 0; i < gates.size(); i++) {
		if(visited.count(gates[i]))		
			continue;
		pool<SigBit> cut_selected;
		if (best_Cell2Cell_Matched.count(gates[i])){	//当前单元存在双输出单元对
			Cell * cell_matched = best_Cell2Cell_Matched[gates[i]];
			pool<Cell *> dual_pair;
			dual_pair.insert(gates[i]);
			dual_pair.insert(cell_matched);
			cut_selected = best_dual_cell2cuts[dual_pair];	//取优先双输出cut
			SigBit outbit1 = GetCellOutput(gates[i]);
			SigBit outbit2 = GetCellOutput(cell_matched);
			UpdateCutDepthAf(cut_selected, gates[i], outbit1, outbit2);
			visited.insert(cell_matched);
		}
		else {	//否则利用原单输出逻辑映射
			SigBit outbit = GetCellOutput(gates[i]);
			if(!GetBest_K_single_Cut(gates[i],cut_selected)){
				log_error(" not selected cut %s\n", gates[i]->name.c_str());
			}
			UpdateCutDepthAf(cut_selected, gates[i], outbit);	//更新参数
		}
	}
	return true;
}


bool SelectedIsBetter(pool <SigBit> &tmpcut, pool <SigBit> &cut_selected, pool <Cell *> &pair_tmp, pool <Cell *> &pair_selected)
{
	// Return true if tmpcut is better than cut_selected.
	// Priority: dual-output > smaller depth > fewer pins > smaller area-flow.

	// 0) Prefer dual-output pairing
	if (pair_tmp.size() != pair_selected.size())
		return pair_tmp.size() > pair_selected.size();

	// 1) Evaluate tmp (keep the original estimation model)
	float tmp_depth = -1e9;
	float tmp_af = 1;
	float tmp_fanout_est = 0;

	for (auto &bit : tmpcut) {
		tmp_depth = max(bit2depth[bit], tmp_depth);
		tmp_af += bit2af[bit];
	}

	for (auto &cell : pair_tmp)
		tmp_fanout_est += GetEstimatedFanout(GetCellOutput(cell));
	tmp_af = tmp_af / (tmp_fanout_est / pair_tmp.size());

	// 2) Evaluate selected (keep the original estimation model)
	float selected_depth = -1e9;
	float selected_af = 1;
	float selected_fanout_est = 0;

	for (auto &bit : cut_selected) {
		selected_depth = max(bit2depth[bit], selected_depth);
		selected_af += bit2af[bit];
	}

	for (auto &cell : pair_selected)
		selected_fanout_est += GetEstimatedFanout(GetCellOutput(cell));
	selected_af = selected_af / (selected_fanout_est / pair_selected.size());

	// 3) Smaller depth wins (same threshold as the original code)
	if (tmp_depth < selected_depth - 0.01)
		return true;
	if (tmp_depth > selected_depth + 0.01)
		return false;

	// 4) Fewer pins wins
	if (tmpcut.size() < cut_selected.size())
		return true;
	if (tmpcut.size() > cut_selected.size())
		return false;

	// 5) Smaller area-flow wins
	return tmp_af < selected_af;
}

pool<Cell*> GetDownwardNeighbors(Cell* start, int depth_limit = 8)
{
    pool<Cell*> result;
    queue<pair<Cell*, int>> q;

    // 阶段 1: 向下遍历
    q.push({start, 0});
    result.insert(start);

    while (!q.empty()) {
        auto [cur, depth] = q.front(); q.pop();
        if (depth >= depth_limit) continue;


		pool<SigBit> inputs;                 // 用于获取当前单元的输入集合
		GetCellInputsSet(cur, inputs);

        for (auto inbit : inputs) {
            Cell* driver = bit2driver[inbit];
            if (!IsCombinationalGate(driver)) continue;
            if (result.count(driver)) continue;

            result.insert(driver);
            q.push({driver, depth + 1});
        }
    }

    // 阶段 2: 回溯遍历（左右邻居），使用单输出
    queue<pair<Cell*, int>> q_back;
    vector<Cell*> snapshot(result.begin(), result.end()); // 遍历result快照
    for (auto cell : snapshot) {
        q_back.push({cell, 0});
    }

    while (!q_back.empty()) {
        auto [cur, depth] = q_back.front(); q_back.pop();
        if (depth >= depth_limit) continue;

        SigBit outbit = GetCellOutput(cur);  // 单输出
        for (auto reader : bit2reader[outbit]) {
            if (!IsCombinationalGate(reader)) continue;
            if (result.count(reader)) continue;

            result.insert(reader);
            q_back.push({reader, depth + 1});
        }
    }

    return result;
}


bool CutMerging(const pool<SigBit> &cut1,
                const pool<SigBit> &cut2,
                pool<SigBit> &merged_cut, SigBit bit1, SigBit bit2)
{
    merged_cut.clear();
    pool<SigBit> inter;
    merged_cut = cut1;

    // 求交集与并集
    for (auto b : cut2) {
        if (cut1.count(b))
            inter.insert(b);
        merged_cut.insert(b);
    }

    // 条件：交集非空、并集小于等于 I_dual
    if (merged_cut.size() > I_dual) return false;
	if(merged_cut.count(bit1) || merged_cut.count(bit2)) return false;


    return true;
}

// evaluate SigBit out is true or false base on inputs(bit_map)


State StateEval(dict<SigBit, State> &bit_map, SigBit out) //计算逻辑值，返回S0/S1/Sx
{
	if (bit_map.count(out)) { //如果out已经有值，直接返回
		return bit_map[out];
	}
	Cell *cell = bit2driver[out]; //获得out的驱动单元
	if (!cell) {
		return State::Sx; //没有驱动单元，返回未定义
	}

	vector<SigBit> bits = cell2bits[cell]; //获得cell的输入输出信号集合
	if (IsAND(cell)) {
		SigBit tout = bits[0]; //
		for (size_t i = 1; i < bits.size(); i++) {
			State tmp = StateEval(bit_map, bits[i]);
			if (tmp == State::S0) {
				bit_map[tout] = State::S0;
				return State::S0;
			} else if (tmp == State::S1) {
				continue;
			} else {
				log_error("Cannot evaluate %s \n", log_signal(tout));
				bit_map[tout] = State::Sx;
				return State::Sx;
			}
		}
		return State::S1;
	} else if (IsOR(cell)) {
		SigBit tout = bits[0];
		for (size_t i = 1; i < bits.size(); i++) {
			State tmp = StateEval(bit_map, bits[i]);
			if (tmp == State::S1) {
				bit_map[tout] = State::S1;
				return State::S1;
			} else if (tmp == State::S0) {
				continue;
			} else {
				log_error("Cannot evaluate %s \n", log_signal(tout));
				bit_map[tout] = State::Sx;
				return State::Sx;
			}
		}
		return State::S0;
	} else if (IsNOT(cell)) {
		SigBit tout = bits[0];
		State tmp = StateEval(bit_map, bits[1]);
		if (tmp == State::S0) {
			bit_map[tout] = State::S1;
			return State::S1;
		} else if (tmp == State::S1) {
			bit_map[tout] = State::S0;
			return State::S0;
		} else {
			log_error("Cannot evaluate %s \n", log_signal(tout));
		}
	} else if (IsMUX(cell)) {
		SigBit tout = bits[0];
		SigSpec sig = cell->getPort(ID(S));
		sig = sigmap(sig);
		log_assert(sig.size());
		SigBit sel_bit = sig[0];
		sig = cell->getPort(ID(A));
		sig = sigmap(sig);
		log_assert(sig.size());
		SigBit i0_bit = sig[0];
		sig = cell->getPort(ID(B));
		sig = sigmap(sig);
		log_assert(sig.size());
		SigBit i1_bit = sig[0];
		State sel_state = StateEval(bit_map, sel_bit);
		if (sel_state == State::S0) {
			State tmp = StateEval(bit_map, i0_bit);
			bit_map[tout] = tmp;
			return tmp;
		} else if (sel_state == State::S1) {
			State tmp = StateEval(bit_map, i1_bit);
			bit_map[tout] = tmp;
			return tmp;
		}
	} else if (IsXOR(cell)) {
		SigBit tout = bits[0];
		State tmp0 = StateEval(bit_map, bits[1]);
		State tmp1 = StateEval(bit_map, bits[2]);
		if (tmp0 == State::Sx || tmp1 == State::Sx) {
			log_error("Cannot evaluate %s \n", log_signal(tout));
			bit_map[tout] = State::Sx;
			return State::Sx;
		} else if (tmp0 == tmp1) {
			bit_map[tout] = State::S0;
			return State::S0;
		} else {
			bit_map[tout] = State::S1;
			return State::S1;
		}
	} else {
		log_error("unhandled cell %s \n", cell->type.c_str());
	}
	return State::Sx;
}

vector<bool> GetCutInit(const vector<SigBit> &cut, SigBit out) //获取cut的初始化值，包括真值表和逻辑值，返回一个布尔向量
{
	log_assert(cut.size() <= LUT_SIZE && cut.size() >= 1);
	size_t bits_num = size_t(1 << cut.size()); //2^n个输入组合
	vector<bool> cut_init(bits_num, false); //返回值，真值表
	for (size_t i = 0; i < bits_num; i++) { //遍历每个输入组合
		dict<SigBit, State> bit_map; //存放当前输入组合下每个输入信号的逻辑值
		for (size_t n = 0; n < cut.size(); n++) //遍历cut中的每个输入信号
			bit_map[cut[n]] = ((i >> n) & 1) ? State::S1 : State::S0; //根据当前组合的二进制位设置输入信号的逻辑值

		State value = StateEval(bit_map, out); //调用StateEval函数，计算输出信号的逻辑值
		if (value == State::Sx) { //如果输出信号的逻辑值未定义，则报错
			log_error("Cannot evaluate %s \n", log_signal(out));
		}
		cut_init[i] = value == State::S1; //将输出信号的逻辑值存入返回值中
	}
	return cut_init;
}

//在module中添加一个LUT单元，返回该cell，单元包含真值表和输入输出端口
RTLIL::Cell *addLut(Module *module, const pool<SigBit> &cut, const RTLIL::SigBit &sig_z) 
{
	log_assert(cut.size() <= I_single && cut.size() >= 1); //断言cut大小合法
	vector<SigBit> vcut; //将pool<SigBit>转换为vector<SigBit>
	for (auto bit : cut) { //遍历pool中的每个SigBit
		vcut.push_back(bit); //将SigBit添加到vector中
	}
	vector<bool> cut_init_bools = GetCutInit(vcut, sig_z); //获取cut的初始化值，包括真值表和逻辑值，返回一个布尔向量
	Cell *drv = bit2driver[sig_z]; //获得sig_z的驱动单元
	log_assert(drv);
	IdString name = drv->name;
	string new_name = string(name.c_str()) + "_lut";
	Cell *cell = nullptr;
	if (using_internel_lut_type) {
		// instantiate $lut, need call techmap pass
		cell = module->addCell(IdString(new_name), ID($lut));
		cell->parameters[ID::WIDTH] = RTLIL::Const(vcut.size());
		cell->parameters[ID::LUT] = RTLIL::Const(cut_init_bools);

		cell->setPort(ID(A), vcut);
		cell->setPort(ID(Y), sig_z);
		cell->set_src_attribute(drv->get_src_attribute());
	} else {
		IdString types[] = {ID(GTP_LUT1), ID(GTP_LUT2), ID(GTP_LUT3), ID(GTP_LUT4), ID(GTP_LUT5), ID(GTP_LUT6)};
		cell = module->addCell(RTLIL::IdString(new_name), types[vcut.size() - 1]);
		cell->parameters[ID::INIT] = RTLIL::Const(cut_init_bools);
		for (size_t i = 0; i < vcut.size(); ++i) {
			string pin_name = "\\I" + to_string(i);
			cell->setPort(RTLIL::IdString(pin_name), vcut[i]);
		}
		cell->setPort(ID(Z), sig_z);
		cell->set_src_attribute(drv->get_src_attribute());
	}
	return cell;
}
// map selected cut in bit2cut to GTP_LUTn

static RTLIL::Const const_from_u64(uint64_t v)
{
	vector<RTLIL::State> bits(64, RTLIL::State::S0);
	for (int i = 0; i < 64; i++)
		if ((v >> i) & 1) bits[i] = RTLIL::State::S1;
	return RTLIL::Const(bits);
}

// 根据packinfo生成LUT6D
static RTLIL::Cell *emitLut6DFromInfo(Module *module, RTLIL::SigBit z, RTLIL::SigBit z5, const PackInfo &info)
{
	Cell *drv = bit2driver[z];
	log_assert(drv);
	string new_name = drv ? (string(drv->name.c_str()) + "_lut6d") : "\\lut6d";
	Cell *cell = module->addCell(IdString(new_name), ID(GTP_LUT6D));

	cell->parameters[ID(INIT)] = const_from_u64(info.init64);

	for (int i = 0; i < 5; i++) {
		string pin = "\\I" + std::to_string(i);
		cell->setPort(IdString(pin), info.x[i]);
	}
	cell->setPort(IdString("\\I5"), info.i5);

	cell->setPort(ID(Z),  z);
	cell->setPort(ID(Z5), z5);

	if (drv) cell->set_src_attribute(drv->get_src_attribute());
	return cell;
}


bool RemoveConstInput(vector<SigBit> &inputs, Const& init)
{
	if (init.size() != (1 << inputs.size())) {
    log_error("INIT size mismatch: expected %d, got %d", (1 << inputs.size()), init.size());
	}
	for (size_t i = 0; i< inputs.size(); ++i)
	{
		SigBit bit = inputs[i];
		if (bit.is_wire()) {
			continue;
		}
		bool is_vcc = bit.data==State::S1;
		Const ninit;
		for(int j=0; j <init.size(); ++j) {
			size_t mask  = size_t(1<<i);
			if (bool(j&mask) == is_vcc) {
				ninit.append(init.at(j));
			}
		}
		init = ninit;
		inputs.erase(inputs.begin() + i);
		--i;
	}
	return true;
}


static uint32_t depmask32(uint32_t tt32)
{
	uint32_t m = 0;
	for (int i = 0; i < 5; i++) {
		int mask = 1 << i;
		for (int idx = 0; idx < 32; idx++) {
			int j = idx ^ mask;
			if (((tt32 >> idx) & 1) != ((tt32 >> j) & 1)) { m |= (1u << i); break; }
		}
	}
	return (uint32_t)m;
}

// 从 64-bit tt 中提取某个变量 sel_idx 的 cofactor（sel=0/1），得到 32-bit（去掉 sel 维）
static uint32_t cofactor32(uint64_t tt64, int sel_idx, int sel_val)
{
	uint32_t out32 = 0;
	for (int idx = 0; idx < 64; idx++) {
		if (((idx >> sel_idx) & 1) != sel_val) continue;

		int low  = idx & ((1 << sel_idx) - 1);
		int high = idx >> (sel_idx + 1);
		int idx2 = low | (high << sel_idx); // 压缩掉 sel 这一维

		if ((tt64 >> idx) & 1)
			out32 |= (1u << idx2);
	}
	return out32;
}

// cut -> vars(sorted) + CutKey
static CutKey make_cutkey_from_pool(const pool<RTLIL::SigBit> &cut, vector<RTLIL::SigBit> &vars_out)
{
	vars_out.clear();
	for (auto b : cut) {
		RTLIL::SigBit bb = sigmap(b);
		if (bb.is_wire())
			vars_out.push_back(bb);
	}
	std::sort(vars_out.begin(), vars_out.end(), sigbit_less_cache);

	CutKey ck;
	ck.n = (uint8_t)vars_out.size();
	for (int i = 0; i < 6; i++)
		ck.bits[i] = (i < (int)vars_out.size()) ? vars_out[i] : RTLIL::SigBit(State::S0);
	return ck;
}

// 安全计算真值表：遇到 Sx 直接失败（避免 log_error 终止 pass）
static bool get_tt_cached(const CutKey &ck, const vector<RTLIL::SigBit> &vars_sorted,
                          RTLIL::SigBit out, uint64_t &tt)
{
	TTKey key;
	key.out = sigmap(out);
	key.cut = ck;

	if (tt_cache.count(key)) {
		tt = tt_cache.at(key);
		return true;
	}

	int n = ck.n;
	if (n <= 0 || n > 6) return false;

	int N = 1 << n;
	tt = 0;

	dict<RTLIL::SigBit, RTLIL::State> bit_map;
	for (int i = 0; i < N; i++) {
		bit_map.clear();
		for (int k = 0; k < n; k++)
			bit_map[vars_sorted[k]] = ((i >> k) & 1) ? RTLIL::State::S1 : RTLIL::State::S0;

		RTLIL::State v = StateEval(bit_map, key.out);
		if (v == RTLIL::State::Sx) return false;
		if (v == RTLIL::State::S1) tt |= (1ull << i);
	}

	tt_cache[key] = tt;
	return true;
}

// 核心：返回“如何用一个 LUT6D 实现 (z,z5)+cut”的完整信息
static PackInfo GetPackInfoDirected(const pool<RTLIL::SigBit> &cut, RTLIL::SigBit z, RTLIL::SigBit z5)
{
	vector<RTLIL::SigBit> vars;
	CutKey ck = make_cutkey_from_pool(cut, vars);

	PackKey pk;
	pk.z  = sigmap(z);
	pk.z5 = sigmap(z5);
	pk.cut = ck;

	if (pack_cache.count(pk))
		return pack_cache.at(pk);

	PackInfo info;
	info.ok = false;

	// n==0 或 n>6：直接失败
	if (ck.n == 0 || ck.n > 6) {
		pack_cache[pk] = info;
		return info;
	}

	// 先拿到 z / z5 的 truth table（按 vars_sorted 的位序）
	uint64_t ttZ = 0, ttZ5 = 0;
	if (!get_tt_cached(ck, vars, pk.z,  ttZ) || !get_tt_cached(ck, vars, pk.z5, ttZ5)) {
		pack_cache[pk] = info;
		return info;
	}

	// -------------------------
	// 情况 A：|vars| <= 5
	// 两个 LUT5 塞进 LUT6D，I5 固定 = 1（Z 走高半，Z5 走低半）
	// -------------------------
	if (ck.n <= 5) {
		uint32_t z32 = 0, z532 = 0;
		int n = ck.n;
		int N = 1 << n;
		for (int i = 0; i < 32; i++) {
			int src = i & (N - 1); // don't-care expansion by repetition
			if ((ttZ  >> src) & 1)  z32  |= (1u << i);
			if ((ttZ5 >> src) & 1)  z532 |= (1u << i);
		}

		// 端口顺序：I0..I4 = vars（不足补0），I5=1
		for (int i = 0; i < 5; i++)
			info.x[i] = (i < (int)vars.size()) ? vars[i] : RTLIL::SigBit(State::S0);
		info.i5 = RTLIL::SigBit(State::S1);

		info.init64 = (uint64_t)z532 | (uint64_t(z32) << 32);

		info.Z = z;
		info.Z5 = z5;

		//保留“共同依赖输入”约束：
		info.ok = ((depmask32(z32) & depmask32(z532)) != 0);

		pack_cache[pk] = info;
		return info;
	}

	// -------------------------
	// 情况 B：|vars| == 6
	// 枚举 sel_idx：要求 Z5 不依赖 sel，且 Z(sel=0)=Z5
	// -------------------------
	for (int sel_idx = 0; sel_idx < 6; sel_idx++) {
		uint32_t z5_0 = cofactor32(ttZ5, sel_idx, 0);
		uint32_t z5_1 = cofactor32(ttZ5, sel_idx, 1);
		if (z5_0 != z5_1) continue;         // Z5 必须独立于 I5

		uint32_t z_0  = cofactor32(ttZ,  sel_idx, 0);
		if (z_0 != z5_0) continue;          // 结构约束：Z(I5=0)=Z5

		uint32_t z_1  = cofactor32(ttZ,  sel_idx, 1); // 作为 LUTb（高半）

		// 端口顺序：I0..I4 = vars 去掉 sel（保持相对顺序），I5 = sel
		int p = 0;
		for (int i = 0; i < 6; i++)
			if (i != sel_idx)
				info.x[p++] = vars[i];
		info.i5 = vars[sel_idx];

		info.init64 = (uint64_t)z5_0 | (uint64_t(z_1) << 32);

		//保留“共同依赖输入”：要求两输出对 I0..I4 至少共享一个依赖变量
		uint32_t dm = depmask32(z5_0) & depmask32(z_1);
		if (dm == 0) continue;

		info.Z = z;
		info.Z5 = z5;

		info.ok = true;
		break;
	}

	pack_cache[pk] = info;
	return info;
}

static PackInfo GetPackInfo(const pool<RTLIL::SigBit> &cut_union,
                            RTLIL::SigBit outA,
                            RTLIL::SigBit outB)
{
    // 先构建 CutKey（与 GetPackInfoDirected 内部一致）
    vector<RTLIL::SigBit> vars;
    CutKey ck = make_cutkey_from_pool(cut_union, vars);

    // 规范化 pair 做无序缓存 key
    RTLIL::SigBit ca = sigmap(outA);
    RTLIL::SigBit cb = sigmap(outB);
    canonical_pair(ca, cb);

    PackKeyU ku;
    ku.a = ca; ku.b = cb; ku.cut = ck;

    if (pack_cache_u.count(ku))
        return pack_cache_u.at(ku);

    PackInfo info;

    // nvars<=5：两 LUT5 模式本质对称，两个方向都能实现
    // 为了稳定输出，固定选择：较小者当 Z5（低半），另一者当 Z（高半）
    if (ck.n <= 5) {
        RTLIL::SigBit Z5 = sigbit_less_cache(outA, outB) ? outA : outB;
        RTLIL::SigBit Z  = (Z5 == outA) ? outB : outA;

        info = GetPackInfoDirected(cut_union, Z, Z5);
        // 理论上只要 StateEval 不出 Sx 应该 ok
        pack_cache_u[ku] = info;
        return info;
    }

    // nvars==6：必须试两个方向（结构非对称）
    PackInfo ab = GetPackInfoDirected(cut_union, outA, outB);
    if (ab.ok) {
        pack_cache_u[ku] = ab;
        return ab;
    }

    PackInfo ba = GetPackInfoDirected(cut_union, outB, outA);
    if (ba.ok) {
        pack_cache_u[ku] = ba;
        return ba;
    }

    // 两个方向都失败
    info.ok = false;
    pack_cache_u[ku] = info;
    return info;
}

static bool CanPackLUT6D_Fast(const pool<RTLIL::SigBit> &cut,
                               RTLIL::SigBit outA,
                               RTLIL::SigBit outB)
{
    return GetPackInfo(cut, outA, outB).ok;
}

// -----------------------------------------------------------------------------
// Algorithm helpers (only used by GlobalDualCutMapping)
// -----------------------------------------------------------------------------

struct CutScore
{
	float depth = 0;
	float af = 0;
	int pins = 0;
	int pair_sz = 1;
};

// Evaluate a (cut, pair) candidate with the SAME depth/af model used in SelectedIsBetter.
static inline CutScore EvalPairCutScore(const pool<SigBit> &cut, const pool<Cell *> &pair)
{
	CutScore s;
	s.pins = (int)cut.size();
	s.pair_sz = (int)pair.size();

	float d = -1e9;
	float af_sum = 1;

	for (auto &bit : cut) {
		d = max(bit2depth[bit], d);
		af_sum += bit2af[bit];
	}

	float fanout_sum = 0;
	for (auto &cell : pair)
		fanout_sum += GetEstimatedFanout(GetCellOutput(cell));

	s.depth = d;
	s.af = af_sum / (fanout_sum / pair.size());
	return s;
}

// Prefer: larger pair_sz -> smaller depth -> smaller pins -> smaller af
static inline bool BetterCutScore(const CutScore &a, const CutScore &b)
{
	if (a.pair_sz != b.pair_sz) return a.pair_sz > b.pair_sz;
	if (abs(a.depth - b.depth) > 0.01) return a.depth < b.depth;
	if (a.pins != b.pins) return a.pins < b.pins;
	return a.af < b.af;
}

// Collect Top-K dual cuts for a cell based on (depth, pins, af).
// K is small, so O(N*K) insertion is fine.
static inline void CollectTopKDualCuts(Cell *cell, int K, vector<pool<SigBit>> &cuts_out)
{
	cuts_out.clear();
	if (!cell) return;
	if (!cell2K_dual_cuts.count(cell)) return;

	vector<pair<CutScore, pool<SigBit>>> best;
	best.reserve(K);

	for (auto &it : cell2K_dual_cuts[cell]) {
		const pool<SigBit> &cut = it.first;

		pool<Cell *> single_pair;
		single_pair.insert(cell);
		CutScore sc = EvalPairCutScore(cut, single_pair);

		int pos = 0;
		while (pos < (int)best.size()) {
			if (BetterCutScore(sc, best[pos].first))
				break;
			pos++;
		}

		if (pos < K) {
			best.insert(best.begin() + pos, {sc, cut});
			if ((int)best.size() > K) best.pop_back();
		}
	}

	for (auto &x : best)
		cuts_out.push_back(x.second);
}

// Backward propagation mapping (layer-based + same-layer merging + runtime expansion).
// Only mapping algorithm logic is modified here.
void GlobalDualCutMapping(Module *module, const pool<SigBit> &prime_inputs, const pool<SigBit> &prime_outputs,
                          dict<SigBit, pool<SigBit>> &bit2cut)
{
	dict<SigBit, pool<SigBit>> map_result;
	dict<SigBit, size_t> bit2fanout_bwd;

	pool<Cell *> visited;
	pool<Cell *> s_for_check;
	std::priority_queue<std::pair<float, Cell*>> pq;

	Cell2Cell_Matched.clear();
	dual_cell2cuts.clear();

	for (SigBit po : prime_outputs) {
		if (bit2driver.count(po)) {
			Cell *drv_cell = bit2driver[po];
			if (IsCombinationalGate(drv_cell)) {
				if (!s_for_check.count(drv_cell)) {
					s_for_check.insert(drv_cell);
					pq.push({bit2depth[po], drv_cell});
				}
			}
		}
		bit2fanout_bwd[po] = 0;
	}

	const float LAYER_EPS = 0.01f;
	const int   TOPK_ENUM = 24;
	const int   NEI_DEPTH = 8;

	auto push_driver = [&](SigBit bit) {
		if (bit2driver.count(bit) && !prime_inputs.count(bit)) {
			Cell *drv_cell = bit2driver[bit];
			if (IsCombinationalGate(drv_cell) && !visited.count(drv_cell)) {
				if (!s_for_check.count(drv_cell)) {
					s_for_check.insert(drv_cell);
					pq.push({bit2depth[bit], drv_cell});
				}
			}
		}
	};

	auto finalize_single = [&](Cell *root, const pool<SigBit> &cut_selected,
	                           const pool<SigBit> &best_single_cut)
	{
		SigBit outbit = GetCellOutput(root);
		float cone_h = bit2height[outbit];

		pool<Cell *> cone1 = cell2K_single_cuts[root][best_single_cut];
		for (Cell *cell : cone1) {
			SigBit tmpbit = GetCellOutput(cell);
			bit2height[tmpbit] = max(bit2height[tmpbit], cone_h);
		}

		if (!map_result.count(outbit))
			map_result[outbit] = cut_selected;
		else
			log_error("found cycle at %s\n", log_signal(outbit));

		for (auto &bit : cut_selected) {
			bit2fanout_bwd[bit]++;
			bit2height[bit] = max(bit2height[bit], cone_h + 1);
			push_driver(bit);
		}

		visited.insert(root);
	};

	auto finalize_pair = [&](Cell *a, Cell *b,
	                         const pool<SigBit> &cut_selected,
	                         const pool<SigBit> &a_best_single,
	                         const pool<SigBit> &b_best_single,
	                         const pool<SigBit> &b_cone_cut_for_height)
	{
		SigBit outa = GetCellOutput(a);
		SigBit outb = GetCellOutput(b);

		float cone_h = bit2height[outa];
		cone_h = max(cone_h, bit2height[outb]);

		Cell2Cell_Matched[a] = b;
		Cell2Cell_Matched.insert(b);
		Cell2Cell_Matched[b] = a;

		pool<Cell *> pair_selected;
		pair_selected.insert(a);
		pair_selected.insert(b);

		dual_cell2cuts.insert(pair_selected);
		dual_cell2cuts[pair_selected] = cut_selected;

		pool<Cell *> cone2 = cell2K_single_cuts[b][b_cone_cut_for_height];
		for (Cell *cell : cone2) {
			SigBit tmpbit = GetCellOutput(cell);
			bit2height[tmpbit] = max(bit2height[tmpbit], cone_h);
		}

		pool<Cell *> cone1 = cell2K_single_cuts[a][a_best_single];
		for (Cell *cell : cone1) {
			SigBit tmpbit = GetCellOutput(cell);
			bit2height[tmpbit] = max(bit2height[tmpbit], cone_h);
		}

		if (!map_result.count(outa))
			map_result[outa] = cut_selected;
		else
			log_error("found cycle at %s\n", log_signal(outa));

		for (auto &bit : cut_selected) {
			bit2fanout_bwd[bit]++;
			bit2height[bit] = max(bit2height[bit], cone_h + 1);
			push_driver(bit);
		}

		visited.insert(a);
		visited.insert(b);
		s_for_check.erase(b);
	};

	while (!pq.empty())
	{
		float cur_d = pq.top().first;

		vector<Cell *> layer;
		while (!pq.empty() && abs(pq.top().first - cur_d) < LAYER_EPS) {
			Cell *c = pq.top().second;
			pq.pop();
			if (!c || visited.count(c)) continue;
			s_for_check.erase(c);
			if (!IsCombinationalGate(c)) continue;
			layer.push_back(c);
		}
		if (layer.empty()) continue;

		pool<Cell *> layer_set;
		for (auto *c : layer) layer_set.insert(c);

		dict<Cell *, pool<SigBit>> best_single;
		dict<Cell *, pool<SigBit>> best_dual;

		pool<Cell *> rem;
		for (auto *c : layer) {
			pool<SigBit> cs, cd;
			if (!GetBest_K_single_Cut(c, cs)) continue;
			best_single[c] = cs;
			if (GetBest_K_dual_Cut(c, cd))
				best_dual[c] = cd;
			else
				best_dual[c] = cs;
			rem.insert(c);
		}
		if (rem.empty()) continue;

		// PASS-1: side-fanout insertion within best single cone (same layer)
		struct PairCand {
			Cell *a = nullptr;
			Cell *b = nullptr;
			pool<SigBit> cut;
			CutScore score;
		};

		vector<PairCand> side_cands;
		side_cands.reserve(layer.size());

		for (auto *a : layer) {
			if (!rem.count(a)) continue;

			const pool<SigBit> &cutA = best_single[a];
			SigBit outa = GetCellOutput(a);

			const pool<Cell *> &coneA = cell2K_single_cuts[a][cutA];

			bool found = false;
			PairCand best;

			for (auto *b : coneA) {
				if (!b || b == a) continue;
				if (!rem.count(b)) continue;
				if (!layer_set.count(b)) continue;

				SigBit outb = GetCellOutput(b);
				if (!CanPackLUT6D_Fast(cutA, outa, outb))
					continue;

				pool<Cell *> pair_tmp;
				pair_tmp.insert(a);
				pair_tmp.insert(b);
				CutScore sc = EvalPairCutScore(cutA, pair_tmp);

				PairCand cand;
				cand.a = a;
				cand.b = b;
				cand.cut = cutA;
				cand.score = sc;

				if (!found || BetterCutScore(cand.score, best.score)) {
					best = cand;
					found = true;
				}
			}

			if (found)
				side_cands.push_back(best);
		}

		// local sort (avoid relying on <algorithm> includes)
		for (size_t i = 0; i < side_cands.size(); i++) {
			for (size_t j = i + 1; j < side_cands.size(); j++) {
				if (BetterCutScore(side_cands[j].score, side_cands[i].score))
					std::swap(side_cands[i], side_cands[j]);
			}
		}

		for (auto &pc : side_cands) {
			if (!rem.count(pc.a) || !rem.count(pc.b)) continue;
			finalize_pair(pc.a, pc.b, pc.cut, best_single[pc.a], best_single[pc.b], best_single[pc.b]);
			rem.erase(pc.a);
			rem.erase(pc.b);
		}

		// PASS-2: same-layer identical-input merge (best single cut key)
		dict<CutKey, vector<Cell *>> bucket;
		dict<CutKey, pool<SigBit>> key2cut;

		for (auto *c : layer) {
			if (!rem.count(c)) continue;
			vector<SigBit> vars;
			CutKey k = make_cutkey_from_pool(best_single[c], vars);
			bucket[k].push_back(c);
			if (!key2cut.count(k)) key2cut[k] = best_single[c];
		}

		for (auto &it : bucket) {
			auto &vec = it.second;
			if (vec.size() < 2) continue;

			const pool<SigBit> &cut = key2cut[it.first];

			for (size_t i = 0; i < vec.size(); i++) {
				Cell *a = vec[i];
				if (!rem.count(a)) continue;

				SigBit outa = GetCellOutput(a);

				Cell *best_b = nullptr;
				for (size_t j = i + 1; j < vec.size(); j++) {
					Cell *b = vec[j];
					if (!rem.count(b)) continue;
					SigBit outb = GetCellOutput(b);
					if (CanPackLUT6D_Fast(cut, outa, outb)) {
						best_b = b;
						break;
					}
				}

				if (best_b) {
					finalize_pair(a, best_b, cut, best_single[a], best_single[best_b], best_single[best_b]);
					rem.erase(a);
					rem.erase(best_b);
				}
			}
		}

		// PASS-3: runtime expansion (Top-K dual cuts; same-key pair first)
		dict<CutKey, vector<Cell *>> exp_bucket;
		dict<CutKey, pool<SigBit>> exp_key2cut;

		for (auto *c : layer) {
			if (!rem.count(c)) continue;

			vector<pool<SigBit>> topcuts;
			CollectTopKDualCuts(c, TOPK_ENUM, topcuts);

			for (auto &cut : topcuts) {
				vector<SigBit> vars;
				CutKey k = make_cutkey_from_pool(cut, vars);
				exp_bucket[k].push_back(c);
				if (!exp_key2cut.count(k)) exp_key2cut[k] = cut;
			}
		}

		for (auto &it : exp_bucket) {
			auto &vec = it.second;
			if (vec.size() < 2) continue;

			const pool<SigBit> &cut = exp_key2cut[it.first];

			for (size_t i = 0; i < vec.size(); i++) {
				Cell *a = vec[i];
				if (!rem.count(a)) continue;

				SigBit outa = GetCellOutput(a);

				Cell *best_b = nullptr;
				for (size_t j = i + 1; j < vec.size(); j++) {
					Cell *b = vec[j];
					if (!rem.count(b)) continue;
					SigBit outb = GetCellOutput(b);
					if (CanPackLUT6D_Fast(cut, outa, outb)) {
						best_b = b;
						break;
					}
				}

				if (best_b) {
					finalize_pair(a, best_b, cut, best_single[a], best_single[best_b], best_single[best_b]);
					rem.erase(a);
					rem.erase(best_b);
				}
			}
		}

		// PASS-3b: fallback union merge with neighbors (keep original pruning style)
		for (auto *ndeep : layer) {
			if (!rem.count(ndeep)) continue;

			Cell *n = nullptr;

			pool<SigBit> cut_better = best_single[ndeep];
			pool<SigBit> cut_merge = best_dual[ndeep];
			pool<SigBit> tmpcut;
			pool<SigBit> cut_better_2;

			pool<Cell *> pair_selected;
			pair_selected.insert(ndeep);
			pool<SigBit> cut_selected = cut_better;

			SigBit outbit = GetCellOutput(ndeep);

			pool<Cell*> neighbors = GetDownwardNeighbors(ndeep, NEI_DEPTH);

			for (auto &it : neighbors) {
				if (!rem.count(it) || it == ndeep) continue;
				SigBit outbit2 = GetCellOutput(it);

				for (auto &cuts : cell2K_dual_cuts[it]) {
					if (CutMerging(cut_merge, cuts.first, tmpcut, outbit, outbit2)) {
						pool<Cell *> pair_tmp;
						pair_tmp.insert(ndeep);
						pair_tmp.insert(it);

						if (SelectedIsBetter(tmpcut, cut_selected, pair_tmp, pair_selected)) {
							if (!CanPackLUT6D_Fast(tmpcut, outbit, outbit2))
								continue;
							n = it;
							cut_better_2 = cuts.first;
							cut_selected = tmpcut;
							pair_selected = pair_tmp;

							if (!Cell2Cell_Matched.count(ndeep))
								Cell2Cell_Matched.insert(ndeep);
						}
					}
				}
			}

			if (pair_selected.size() > 1 && n != nullptr) {
				finalize_pair(ndeep, n, cut_selected, cut_better, best_single[n],
				              cut_better_2.size() ? cut_better_2 : best_single[n]);
				rem.erase(ndeep);
				rem.erase(n);
			} else {
				finalize_single(ndeep, cut_selected, cut_better);
				rem.erase(ndeep);
			}
		}

		for (auto *c : layer) {
			if (!rem.count(c)) continue;
			finalize_single(c, best_single[c], best_single[c]);
			rem.erase(c);
		}
	}

	// refresh fanout estimate (keep original behavior)
	for (auto &pp : bit2fanout_est) {
		SigBit bit = pp.first;
		size_t fo = pp.second;
		(void)fo;

		if (bit2fanout_bwd.count(bit)) {
			bit2fanout_est[bit] = bit2fanout_bwd[bit];
		} else {
			bit2fanout_est[bit] = 0;
		}
		for (auto reader : bit2reader[bit]) {
			bit2fanout_est[bit] += IsGTP(reader);
		}
	}

	bit2cut.clear();
	for (auto &p : map_result)
		bit2cut[p.first] = p.second;
}

bool ConeToLUTs(Module *module, dict<SigBit, pool<SigBit>> &bit2cut) //将bit2cut中的每个cut映射为一个GTP_LUT单元
{
	static size_t vf_count = 0;
	pool<Cell *> visited;
	for (auto &p : bit2cut) { //遍历bit2cut中的每个cut
		vf_count++; //用于生成唯一的单元名称
		SigBit out1 = p.first; //cut的输出信号
		pool<SigBit> cut = p.second; //cut的输入信号集合
		Cell *drv = bit2driver[out1]; //获得out的驱动单元
		if(!drv || !IsCombinationalGate(drv) || visited.count(drv)) {
			continue; //如果没有驱动单元，或者驱动单元不是组合逻辑单元，跳过
		}
		else if(best_Cell2Cell_Matched.count(drv)){//如果drv存在于双输出单元对中，进行LUT6D综合
			Cell *cell_matched = best_Cell2Cell_Matched[drv];
			SigBit out2 = GetCellOutput(cell_matched); //获得另一个节点的输出
			PackInfo info = GetPackInfo(cut, out1, out2);
			if (!info.ok) log_error("unexpected: cannot pack\n");
			Cell *lut = emitLut6DFromInfo(module, info.Z, info.Z5, info); // 直接用 info 的 Z/Z5 + x/i5/init64
			visited.insert(cell_matched);
			log_assert(lut); //断言添加成功
		}	
		else {
			Cell *lut = addLut(module, cut, out1); //在module中添加一个LUTi单元
			log_assert(lut); //断言添加成功
		}
	}
	for (auto c : module->cells_) { //删除所有的组合逻辑单元
		if (IsCombinationalGate(c.second)) { //如果是组合逻辑单元
			module->remove(c.second); //删除该单元
		}
	}
	return true;
}

bool CheckCellWidth(Module *module) //检查module中的cell类型是否都支持
{
	log_debug("check cell width in module\n");
	for (Cell *cell : module->cells()) {
		if (IsMUX(cell)) {

		} else if (IsAND(cell) || IsOR(cell) || IsXOR(cell)) {

		} else if (IsNOT(cell) || IsGTP(cell)) {

		} else if (cell) {
			log_error("find unsupported cell %s (%s).\n", cell->name.c_str(), cell->type.c_str());
		}
	}

	log_debug("Init driver/reader dict\n");
	for (auto &cell_iter : module->cells_) { // iterate all cells in module
		Cell *cell = cell_iter.second;
		if (!yosys_celltypes.cell_known(cell->type)) {
			log_warning("cell %s (%s) is not a know type.\n", cell->name.c_str(), cell->type.c_str());
			continue;
		}

		vector<SigBit> all_bits;
		vector<SigBit> input_bits;
		for (auto &conn : cell->connections()) { // iterate all ports in cell
			IdString portname = conn.first;
			// (use sigmap to get a uniqe signal name)
			RTLIL::SigSpec sig = sigmap(conn.second);
			if (yosys_celltypes.cell_output(cell->type, portname)) { // is output port
				if (sig.size() == 0) {
					continue;
				}
				if (IsCombinationalCell(cell) && !sig.is_bit()) { // combinational cell output must be 1 bit
					log_error("cell %s %s  sig %s is not a bit=%d\n", cell->name.c_str(), cell->type.c_str(),
						  sig.as_string().c_str(), sig.size());
				}
				for (int i = 0; i < sig.size(); i++) { //一个port可能对应多个bit
					bit2driver[sig[i]] = cell; //记录该bit的驱动单元
					all_bits.push_back(sig[i]); //记录该cell的所有输出信号
				}
			} else if (yosys_celltypes.cell_input(cell->type, portname)) { // is input port
				for (int i = 0; i < sig.size(); i++) {
					bit2reader[sig[i]].push_back(cell); //记录该bit的读单元
					input_bits.push_back(sig[i]); //记录该cell的所有输入信号
				}
			}
		}
		if (all_bits.size() < 1 && cell->type != ID(GTP_GRS)) { // GTP_GRS has no output
			log_warning(" cell %s(%s) have not any output.\n", cell->name.c_str(), cell->type.c_str());
		}
		for (auto bit : input_bits) {
			all_bits.push_back(bit); //将输入信号也加入到all_bits中
		}
		cell2bits[cell] = all_bits; //记录该cell的所有信号（输入和输出）
	}
	return true;
}

struct MapperPass : public Pass { //定义一个继承自 Pass 的 MapperPass 结构体
	MapperPass() : Pass("mapper", "synthesis for Pango FPGA. Mapper main function.") {}
	void help() override
	{
		//   |---v---|---v---|---v---|---v---|---v---|---v---|---v---|---v---|---v---|---v---|
		log("\n");
		log("    mapper [options] [selection]\n");
	}
	bool write_out_black_list;
	void clear_flags() override { write_out_black_list = false; }
	void execute(std::vector<std::string> args, RTLIL::Design *design) override //execute函数是脚本的入口
	{
		log_header(design, "Start MapperPass\n");

		size_t argidx;
		for (argidx = 1; argidx < args.size(); argidx++) { //解析命令行参数
			if (args[argidx] == "-ilut") {
				using_internel_lut_type = true;
				continue;
			}
			if (args[argidx] == "-interation" && argidx + 1 < args.size()) {
				MAX_INTERATIONS = max(atoi(args[++argidx].c_str()), 3);
				continue;
			}
			break;
		}
		extra_args(args, argidx, design); //处理未识别的参数

		Module *module = design->top_module(); //获取当前设计的顶层模块
		if (module == nullptr)
			log_cmd_error("No top module found.\n");

		log_header(design, "Continuing MapperPass pass.\n");
		MapperInit(module);
		MapperMain(module);
		log_pop();
	}
} MapperPass;

struct SynthPangoPass : public ScriptPass { //定义一个继承自 ScriptPass 的 SynthPangoPass 结构体
	SynthPangoPass() : ScriptPass("synth_pango", "synthesis script pass for Pango FPGA. Map gate to GTP_LUT.") {}
	void help() override
	{
		//   |---v---|---v---|---v---|---v---|---v---|---v---|---v---|---v---|---v---|---v---|
		log("\n");
		log("    synth_pango [options] [selection]\n");
	}

	string input_verilog_file;
	string output_verilog_file;
	string top_module_name;
	void clear_flags() override
	{
		using_internel_lut_type = false;
		output_verilog_file = "";
		top_module_name = "";
	}
	void execute(std::vector<std::string> args, RTLIL::Design *design) override //execute函数是脚本的入口
	{
		string run_from, run_to;
		clear_flags();

		size_t argidx;
		for (argidx = 1; argidx < args.size(); argidx++) { //解析命令行参数
			if (args[argidx] == "-top" && argidx + 1 < args.size()) {
				top_module_name = args[++argidx];
				continue;
			}
			if (args[argidx] == "-input" && argidx + 1 < args.size()) {
				input_verilog_file = args[++argidx];
				continue;
			}
			if (args[argidx] == "-interation" && argidx + 1 < args.size()) {
				MAX_INTERATIONS = max(atoi(args[++argidx].c_str()), 3);
				continue;
			}
			if (args[argidx] == "-run" && argidx + 1 < args.size()) {
				size_t pos = args[argidx + 1].find(':');
				if (pos == std::string::npos)
					break;
				run_from = args[++argidx].substr(0, pos);
				run_to = args[argidx].substr(pos + 1);
				continue;
			}
			break;
		}

		extra_args(args, argidx, design); //处理未识别的参数
		if (!design->full_selection())
			log_cmd_error("This command only operates on fully selected designs!\n");

		log_header(design, "Start synth_pango\n");
		log_push();

		run_script(design, run_from, run_to);

		log_pop();
	}
	void script() override //脚本的主要逻辑
	{
		if (check_label("begin")) {
			run("read_verilog -lib ./pango_lib.v");
			run(stringf("read_verilog -icells %s", input_verilog_file.c_str()));
			if (top_module_name.size() > 0) {
				run(stringf("hierarchy -check -top %s", top_module_name.c_str()));
			}
		}

		Module *module = active_design->top_module(); //获取当前设计的顶层模块
		if (module == nullptr)
			log_cmd_error("No top module found.\n");
		if (top_module_name.size() == 0) {
			top_module_name = module->name.c_str();
		}

		if (check_label("pango")) {
			run(stringf("hierarchy -check -top %s;;", top_module_name.c_str()));
			MapperInit(module);
			MapperMain(module);
		}

		if (check_label("verilog")) {
			run(stringf("write_verilog -noexpr -noattr %s_syn.v", top_module_name.c_str() + 1));
		}
		
		if (check_label("score")) {
			run(stringf("score -before %s -after %s_syn.v", input_verilog_file.c_str(), top_module_name.c_str() + 1));
		}
	}
} SynthPangoPass;
PRIVATE_NAMESPACE_END

